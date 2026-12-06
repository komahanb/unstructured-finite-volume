# Telemetry

If the library of `src/` is mathematics, the programs of `physics/`
applied mathematics and those of `engineering/` applied physics, this
layer is the link between a program and the page that runs it: the
setup sent down to the program, and the records sent up from it. A
test facility's control room sends the condition of a test to the rig
and reads the rig's telemetry back. Here the control room is a page in
claude.ai, and the rig is a program on the machine.

The layer uses the precision of `src/` alone. Programs of `physics/`
and of `engineering/` use it, and it uses neither: a program compiles
`telemetry_link` beside itself, as `engineering/` compiles
`multibody_dynamics`.

| module | what it states |
|---|---|
| `telemetry_link` | a command, the setup of a program: each entry declared once with its name, its group on the page, its kind (real, integer, choice, points, text), its default, its bounds or choices, the conditions under which alone it applies (name=choice|choice, several separated by commas, any of which suffices), and its meaning; an entry of points may be a table, its columns named, each a number, a whole number or a choice of words; read from name=value arguments or a file of such lines, each value checked against its entry, a refusal stating its reason; written as JSON with `--describe`. A downlink, the records of a program: one JSON object a line, its kind and its named numbers, lists and words, flushed as each is written |

## The link

    page  --setup-->  service  --setup.txt-->  program
    page  <--JSON--   service  <--records--    program

- The program declares its entries (`declare`) and reads them
  (`receive`). The declaration is the one source of the setup: the
  service reads it once from `--describe`, checks the page's values
  against it, and writes `setup.txt` from the checked values alone.
  The page draws its panel from the same declaration.
- An entry of the kind points is a list of points of one dimension:
  from a least to a most number of points, each coordinate within its
  bounds. A file writes it as `wall = x y, x y, ...`; a command line as
  `wall=x,y,x,y,...`, without spaces. The page draws such an entry as
  points to move by hand.
- A table is an entry of points whose coordinates are named columns,
  each a number, a whole number or a choice of words, a row a point.
  A file writes it as `intervals = bdf 2 1 360, dirk 3 1 24`; the
  describe writes its columns, and the page draws a row a column with
  a count of rows to set.
- An entry of the kind text takes the rest of its line, one pair of
  enclosing quotes removed, for example the name of a directory. The
  service never takes a text from the page: where the page's value
  differs from the default, the service writes a text of its own, a
  directory it serves, or refuses the run.
- The program writes its records (`downlink`) as it computes. The
  service reads them for the page. The library's own lines, the design
  iterates and the blocks marched, stay in the program's log.

## Programs that use it

- `physics/airfoil/pitching_plunging_airfoil`: the setup's groups are
  physics, section, discretization, shape, design, objective and
  structure. The entry wall of the group shape is of the kind points:
  the control points of the initial wall, when shape is drawn. The
  records are the setup received, the wall used, the wall's control
  points with their design coordinates and rates, the motion at each
  instant, and J and the design found.

      pitching_plunging_airfoil --describe
      pitching_plunging_airfoil instants=3 final_time=0.2 spans_around=4 spans_out=4
      pitching_plunging_airfoil setup.txt
      pitching_plunging_airfoil shape=drawn wall=1,0,1,0.1063,0.9135,0.3004,...

- `physics/cantilever/cantilever_topology`: the groups discretization
  and design. The records are the setup received, the response (J,
  the share of material, its multiplier Lambda and how the iteration
  ended), each density coefficient with its multipliers, and the material
  at the cells of the drawing.

      cantilever_topology --describe
      cantilever_topology design_iterations=5

- `physics/stem/flower_stem`: the groups stem, laws, discretization
  and design. The records are the setup received; with
  `analysis=margin`, the margin at the setup's radius and its rate
  along each span's radius; otherwise the uniform stem, the response (the
  volume, its saving, the margin and its multiplier) and each span's
  radius, stress and multiplier.

      flower_stem --describe
      flower_stem wind_speed=14

- `physics/rotorcraft-dynamics/rotorcraft_dynamics`: the groups
  blades, scenarios, march, functions, design and output. Each blade's
  model is an entry of its own, `blade_0` to `blade_270`, and its
  method and degree, `method_<deg>` and `degree_<deg>`, apply where it
  is flexible; the scenarios and the switches are entries of the
  choices no and yes; `thickness` is of the kind points, one
  coordinate a point, the thickness of each strip; `meshes` is of the
  kind text. The records are the setup received and, for each report
  with its scenario and design, the march at every instant, the
  functions, the derivatives along each design coordinate, the design
  found and each monitored quantity at every instant.

      rotorcraft_dynamics --describe
      rotorcraft_dynamics blade_90=beam 'intervals=bdf 2 1 24' span_points=3
      rotorcraft_dynamics setup.txt

  `intervals` is a table of scheme, order, revolutions and steps a
  revolution, a row an interval; the entries of the flexible blades
  apply where any blade is flexible.

- `physics/van_der_pol/van_der_pol_studies`: the study of windows
  reads `windows`, a table of scheme, order, step and end, a row a
  window.

      van_der_pol_studies study=windows 'windows=dirk 4 0.025 0.5, bdf 4 0.02 1, adams 4 0.0125 1.5'

## The service and the pages

- `rotor_service.py`, the service: an MCP server that runs one
  program at a time in a directory of its own under `runs/`, from the
  executables in `programs/` beside it. It reads each program's
  `--describe`, checks a page's setup against it, writes `setup.txt`,
  counts the instants of a run from the setup, and returns the
  program's records and the lines of its log. It answers on one path,
  `/<secret>/mcp`, the secret in the file `secret` beside it, made at
  its first start and never committed.

      umask 077; python3 rotor_service.py --host-name <host>

- `pages/`, the pages that run the programs through the service: each
  draws its setup panel from the program's declaration, embedded as
  it was at the page's publication, and its results from the records.
  `rotorcraft_dynamics.html` and `van_der_pol_studies.html` are the
  pages as published.
- The four simulators, each a program at one tier of its fidelity, are
  names of their own in the service: `flight_a` and `flight_b` run
  `flight_dynamics`, `satellite_a` and `satellite_b` run
  `satellite_dynamics`, the service fixing the entry `bodies` at `one`
  (A, one rigid body) or `parts` (B, rigid parts on joints) and
  refusing the other. Their notes, `pages/flight_simulator_a.html` and
  the three like it, are written by `pages/simulator_notes.py` from
  `pages/simulator_notes_frame.html`, `pages/simulator_notes_text.py`
  and the recorded flights in `pages/simulator_flights/`, A and B
  under the same inputs:

      python3 pages/simulator_notes.py record <build directories, separated by :>
      SIMULATOR_BUILDS=<build directories, separated by :> python3 pages/simulator_notes.py build

## The headset

`headset/` plays a program's drawings, the `.vtu` files of
`view_paraview_writer`, in a headset's browser by WebXR: a converter to
glTF frames, a page and a server on localhost forwarded over USB. It
reads the drawings alone, and neither the service nor the programs. See
`headset/README.md`.
