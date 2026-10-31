# Engineering

If the library of `src/` is mathematics and the programs of `physics/`
are applied mathematics, this layer is applied physics: what a
rotorcraft workshop designs, builds, tests, measures and certifies, and
the record each of these writes. It uses the physics below it and adds
no work to it; nothing below imports it. Its vocabulary is the
practitioners' (the report *Rotorcraft Engineering Division* and the
page *The Rotorcraft Workshop*).

This first part measures:

| module | what it states |
|---|---|
| `engineering_measure` | a measurand, a field of time with its name, unit, sign convention, frame and position; a limit with its source (facility, rig, article, manual, design) and the document that sets it; a monitor, a measurand against its limits, whose governing limit is the tightest with its source and whose samples past it are alerts; a measurement, one row of a record: a statistic of a measurand at a grain, steady, vibratory, least and greatest with its azimuth, its certificate beside it; a record, its header, rows, tolerance, author and checker |

Beside a simulated row is its certificate, the virtual work defect of
the march at the samples it reduces, as beside a measured value is the
state of its transducer: a row whose certificate exceeds the record's
tolerance is not valid. A record is valid when every row is and a
checker other than its author is named; its means of compliance is
MC8.

## Programs

    ./run.sh

- **`whirl_tower`**: the rotor head with four blades as beams on a
  whirl tower, a revolution at 109.12 rad/s in vacuum. The rig is the
  boundary: the stand fixes the hub and its motor turns it, so that the
  stand's force on the hub is the mount's load and its rate of work
  over the rate is the motor's torque. The record's rows are the shaft
  torque and power and the mount's loads, against the motor's torque
  rating (the facility's) and the mount's load rating (the rig's).

      whirl_tower [steps] [span points] [torque rating] [mount rating] [tolerance] [checker]

  (default 72 steps, 5 span points, 100 N m, 1000 N, 1e4 W, no
  checker). The program's header gives the measured record.
