# Telemetry

If the library of `src/` is mathematics, the programs of `physics/`
applied mathematics and those of `engineering/` applied physics, this
layer is the channel between a program and the page that runs it: the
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
| `telemetry_link` | a command, the setup of a program: each entry declared once with its name, its group on the page, its kind (real, integer, choice, points), its default, its bounds or choices, the choice of another entry under which alone it applies, and its meaning; read from name=value arguments or a file of such lines, each value checked against its entry, a refusal stating its reason; written as JSON with `--describe`. A downlink, the records of a program: one JSON object a line, its kind and its named numbers, lists and words, flushed as each is written |

## The channel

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
- The program writes its records (`downlink`) as it computes. The
  service reads them for the page. The library's own lines, the design
  iterates and the blocks marched, stay in the program's log.

## Programs that use it

- `physics/airfoil/pitching_plunging_airfoil`: the setup's groups are
  physics, section, discretization, shape and design. The entry wall
  of the group shape is of the kind points: the control points of the
  initial wall, when shape is drawn. The records are the setup
  received, the wall used, the wall's control points with their design
  coordinates and rates, the motion at each instant, and J and the
  design found.

      pitching_plunging_airfoil --describe
      pitching_plunging_airfoil instants=3 final_time=0.2 spans_around=4 spans_out=4
      pitching_plunging_airfoil setup.txt
      pitching_plunging_airfoil shape=drawn wall=1,0,1,0.1063,0.9135,0.3004,...
