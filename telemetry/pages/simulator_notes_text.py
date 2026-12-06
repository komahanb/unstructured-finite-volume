"""The prose of the four simulator notes, each a function of the recorded flights at tiers A and B.

Every number in the prose is computed from the records here, so that a flight recorded again rewrites
the note's numbers with it; the numbers the programs measure but do not record (the hinge moments, the
recomposition of the parts) are quoted from the programs' own headers with their conditions.
"""
import math


def _sn():
    import simulator_notes as sn
    return sn


def aircraft_facts(a, b):
    sn = _sn()
    ca, cb = a['instant'], b['instant']
    t = ca['t']
    z = [p[2] for p in ca['place']]
    lows = [(t[k], z[k]) for k in range(1, len(t) - 1) if t[k] > 6 and z[k] < z[k - 1] and z[k] <= z[k + 1]]
    highs = [(t[k], z[k]) for k in range(1, len(t) - 1) if t[k] > 6 and z[k] > z[k - 1] and z[k] >= z[k + 1]]
    ang = [sn.angles(q) for q in ca['euler']]
    bank = [x[0] for x in ang]
    head = [x[2] for x in ang]
    after = [k for k in range(len(t)) if t[k] >= 24.0][0]
    # the tiers: the attitudes' largest difference, and the paths' less the offset at the start
    off = [cb['place'][0][i] - ca['place'][0][i] for i in range(3)]
    turn = max(sn.turned(p, q) for p, q in zip(ca['euler'], cb['euler']))
    path = max(math.dist([x + o for x, o in zip(p, off)], q) for p, q in zip(ca['place'], cb['place']))
    ra, rb = a['records'], b['records']
    return {
        'mass': ra['aircraft']['mass'], 'areas': ra['aircraft']['areas'], 'spans': ra['aircraft']['spans'],
        'slopes': ra['aircraft']['lift_slopes'], 'inertia': ra['aircraft']['inertia'],
        'trim_a': ra['trim'], 'trim_b': rb['trim'], 'bal_a': ra['balance'], 'bal_b': rb['balance'],
        'lows': lows, 'highs': highs, 'period': (lows[-1][0] - lows[0][0]) / max(1, len(lows) - 1) if len(lows) > 1 else float('nan'),
        'speed_lo': min(ca['speed'][k] for k in range(len(t)) if t[k] > 6),
        'speed_hi': max(ca['speed'][k] for k in range(len(t)) if t[k] > 6),
        'roll_24': bank[after], 'roll_end': bank[-1], 'head_end': head[-1],
        'lanchester': math.pi * math.sqrt(2) * ca['speed'][0] / 9.80665,
        'offset': math.sqrt(sum(o * o for o in off)), 'turn': turn, 'path': path,
        'elapsed_a': a['elapsed'], 'elapsed_b': b['elapsed'], 'duration': t[-1],
        'distance': math.dist(ca['place'][0], ca['place'][-1]),
        'defect_before': max(abs(ca['defect'][k]) for k in range(len(t)) if t[k] < 5),
        'defect_mid': ca['defect'][[k for k in range(len(t)) if t[k] >= 15][0]],
    }


def spacecraft_facts(a, b):
    sn = _sn()
    ca, cb = a['instant'], b['instant']
    t = ca['t']
    rz = [r[2] for r in ca['rates']]
    turn = max(sn.turned(p, q) for p, q in zip(ca['euler'], cb['euler']))
    path = max(math.dist(p, q) for p, q in zip(ca['place'], cb['place']))
    rate = max(abs(x[2] - y[2]) for x, y in zip(ca['rates'], cb['rates']))
    wz = [w[2] for w in ca['wheel_speeds']] if 'wheel_speeds' in ca else None
    wzb = [w[2] for w in cb['wheel_speeds']] if 'wheel_speeds' in cb else None
    ra = a['records']
    I = ra['spacecraft']['inertia']
    # the motor's impulse, its torque's mean over a sin^2 pulse half its amplitude, and the bus's rate it
    # leaves by the conservation of angular momentum, the wheel's axial moment apart
    pulse = ra['setup']['wheel_z'][0]
    impulse = pulse[0] * pulse[2] / 2
    after = [k for k in range(len(t)) if t[k] >= pulse[1] + pulse[2]][0]
    return {
        'impulse': impulse, 'rate_pred': -impulse / (I[8] - ra['setup']['wheel_axial']), 'rate_after': rz[after],
        't_after': t[after], 'wheel_scale': b.get('wheel_scale'),
        'mass': ra['spacecraft']['mass'], 'inertia': I, 'areas': ra['spacecraft']['areas'],
        'spans': ra['spacecraft']['spans'], 'bal_a': ra['balance'], 'bal_b': b['records']['balance'],
        'rate_end': rz[-1], 'wheel_end': wz[-1] if wz else float('nan'),
        'wheel_end_b': wzb[-1] if wzb else float('nan'),
        'turn_end': math.degrees(sn.turned(ca['euler'][0], ca['euler'][-1])),
        'turn': turn, 'path': path, 'rate_diff': rate,
        'elapsed_a': a['elapsed'], 'elapsed_b': b['elapsed'], 'duration': t[-1], 'steps': len(t) - 1,
        'altitude': ca['altitude'][0] / 1000,
    }


def _pill(kind, text):
    return '<span class="pill %s">%s</span>' % (kind, text)


# ---------------------------------------------------------------------------------------------------------
# Flight Simulator A
# ---------------------------------------------------------------------------------------------------------

def flight_a_body(a, b, urls, charts, fly):
    g = _sn().g
    f = aircraft_facts(a, b)
    ta, ba = f['trim_a'], f['bal_a']
    I = f['inertia']
    url_b = urls.get('flight_b', '#')
    body = f"""
  <header>
    <div class="kicker">A simulator note · fixed-wing aircraft · tier A, one rigid body</div>
    <h1>Flight Simulator A</h1>
    <p class="lede">How much of an aircraft's flight can one rigid body reproduce? This simulator flies a light aircraft as a single body whose control surfaces act only by changing the lift of the surface they belong to. This note describes what it models, how a flight is set up, what one recorded flight shows, what it costs, and where the simplification stops being adequate.</p>
  </header>

  <h2>1. One body, six motions</h2>
  <p>A rigid body moves in six ways: three translations of its centre of mass and three rotations about it. The simulator describes the translations by the displacement \\(u\\) of the centre of mass and the rotations by four <b>Euler parameters</b> \\((\\eta, \\varepsilon)\\), the components of a unit quaternion. The fourth parameter is removed by one law, \\(\\eta^2 + |\\varepsilon|^2 = 1\\), with a multiplier of its own. Euler parameters are used instead of three angles because they are never singular: a loop or a vertical climb is computed like level flight.</p>
  <p>The aircraft is defined by its shape. The wing, the tailplane and the fin are sheets of NURBS control points, and the fuselage is a tube of NURBS circles. Its mass, its centre of mass and its inertia are integrals over these surfaces, with an areal density for each skin, plus point masses for the engine, the pilot and the fuel. The default aircraft has a mass of {g(f['mass'], 4)} kg, a wing of {g(f['areas'][0])} m² over a span of {g(f['spans'][0])} m, and moments of inertia of {g(I[0], 3)}, {g(I[4], 4)} and {g(I[8], 4)} kg m² about its roll, pitch and yaw axes.</p>

  <h2>2. The air, the engine, and a check that comes free</h2>
  <p>Each lifting surface is cut into strips along its span. A strip lifts in proportion to its own angle of attack, at the slope of a thin section, \\(2\\pi\\) per radian, and drags with a profile coefficient of 0.01; the fuselage adds a drag area of 0.25 m². This is <b>strip theory</b>: each strip is computed as if its neighbours were absent. The slopes of the whole surfaces then follow from their geometry: {g(f['slopes'][0])}, {g(f['slopes'][1])} and {g(f['slopes'][2])} per radian for the wing, the tailplane and the fin.</p>
  <p>Gravity enters through the potential energy \\(V\\). The air's force and moment and the engine's thrust have no potential, so they enter as <b>virtual work</b>, \\(F\\cdot\\delta u + M\\cdot\\delta\\theta\\). The equations of motion are the stationarity of the kinetic energy less the potential energy, \\(T - V\\), together with that virtual work.</p>
  <p>This formulation brings a check with it. The energy \\(E = T + V\\) can change only by the work the load does,</p>
  \\[ E(t) - E(0) = \\int_0^t \\left( F\\cdot v + M\\cdot\\omega \\right) dt , \\]
  <p>so any difference between the two sides is an error of the computation, not of the physics. The simulator records that difference at every instant.</p>

  <h2>3. What tier A leaves out</h2>
  <p>At tier A a control's deflection \\(\\delta\\) changes the lift of the strips behind its hinge: the elevator changes the tailplane's lift, the ailerons the wing's with opposite signs on the two sides, and the rudder the fin's. Nothing moves relative to the airframe. The control surfaces have no mass of their own, no hinge, and no servo that must turn them against the air. <a href="{url_b}">Flight Simulator B</a> adds exactly these.</p>
  <div class="tree">
    <div class="clan a"><h3><span class="ta">Tier A</span>, this simulator</h3><ul>
      <li>one rigid body: 3 displacements, 4 Euler parameters, 1 law</li>
      <li>a deflection is a change of lift, a load on the body</li>
      <li>the loss of a part in flight (an incident) can be flown</li></ul></div>
    <div class="clan b"><h3><span class="tb">Tier B</span></h3><ul>
      <li>five rigid bodies: the airframe, two ailerons, the elevator and the rudder</li>
      <li>each control surface on a hinge, turned by a servo</li>
      <li>hinge moments and the servos' work</li></ul></div>
  </div>

  <h2>4. The trim</h2>
  <p>A flight starts from a <b>trim</b>, a state in which nothing accelerates. The simulator finds it by optimization. The design is three numbers: the pitch angle \\(\\theta_0\\), the elevator's deflection \\(\\delta_0\\) and the thrust \\(T\\). The objective is the thrust, and the laws are that the mean forward and vertical accelerations and the pitch acceleration vanish over the first two steps. Three laws fix three unknowns, so the optimization chooses nothing; what it adds is a multiplier for each law, the thrust that law costs per unit of its demand.</p>
  <p>At 50 m/s the default aircraft trims at a pitch of {g(ta['pitch'])} rad, an elevator deflection of {g(ta['elevator'])} rad and a thrust of {g(ta['thrust'], 4)} N. The multiplier of the forward law is {g(ta['multipliers'][0], 4)} N per m/s², close to the aircraft's mass with the opposite sign, as it should be: one more m/s² of forward acceleration costs the mass in thrust.</p>

  <h2>5. A recorded flight</h2>
  <p>The flight starts from the trim at 50 m/s. The elevator is pulsed by 0.05 rad at 5 s for 2 s, then the ailerons by 0.05 rad at 20 s for 2 s, and the aircraft flies for {g(f['duration'], 2)} s in 1200 steps with no pilot. A pulse rises and falls as \\(\\sin^2\\) in time.</p>
  <p>I expected the elevator pulse to excite the two classical longitudinal modes: a short pitching oscillation that damps within a few seconds, and the <b>phugoid</b>, a slow exchange of height for speed whose period Lanchester estimated as \\(\\pi\\sqrt2\\,V/g\\), {g(f['lanchester'])} s at 50 m/s. I expected the aileron pulse to roll the aircraft and leave it in a gentle turn.</p>
  <figure class="wide">
    {charts}
    <figcaption>The recorded flight at <span class="ta">tier A</span> (solid) and the same inputs at <span class="tb">tier B</span> (dashed); at this scale the two coincide. A flight flown with the panel of section 9 is added in green. Hover for values.</figcaption>
  </figure>
  <div class="finding"><b>The phugoid appears near its classical period.</b> The height reaches its lows at {g(f['lows'][0][0])} s and {g(f['lows'][-1][0])} s, a period of {g(f['period'])} s against Lanchester's {g(f['lanchester'])} s, whose estimate neglects drag and the pitching motion. The speed swings between {g(f['speed_lo'])} and {g(f['speed_hi'])} m/s, opposite in phase to the height, and the oscillation is lightly damped.</div>
  <div class="finding"><b>The roll does not come back.</b> After the aileron pulse the roll reaches {g(f['roll_24'])}° at 24 s and grows slowly to {g(f['roll_end'])}° at {g(f['duration'], 2)} s, while the heading turns by {g(-f['head_end'])}° to starboard. This is the <b>spiral mode</b> of this aircraft, slowly divergent. Nothing corrects it, since the simulator flies no pilot.</div>
  <div class="finding"><b>The energy is accounted for to nine digits.</b> Over the flight the energy fell by {g(-ba['energy_change'] / 1000)} kJ, the height lost exceeding the speed gained. The work-energy defect is {g(ba['theorem_defect'])} J, against {g(ba['gross_supply'] / 1000)} kJ of work moved in and out by the load. It is {g(f['defect_before'])} J or less before the first pulse and grows only while a control moves, so it is the march's error where the inputs change fastest.</div>

  <h2>6. What it costs</h2>
  <p>Each step is solved by Newton's method on 312 equations: the coordinates, their velocities and accelerations at the step's stages, with their laws. The recorded flight of {g(f['duration'], 2)} s took {g(f['elapsed_a'], 2)} s of elapsed time on one processor, about {g(f['elapsed_a'] / f['duration'])} s per second flown. The same flight at tier B took {g(f['elapsed_b'], 3)} s.</p>

  <h2>7. Tier A beside tier B</h2>
  <p>The airframe of tier B is 606.1 kg of the aircraft's {g(f['mass'], 4)} kg; the rest is four flaps on hinges. I therefore expected the two tiers to fly the same path to well below anything a pilot could notice, and to differ only by the flaps' inertia while they move.</p>
  <div class="finding"><b>The two tiers agree to within {g(f['path'] * 100, 2)} cm over {g(f['distance'] / 1000, 2)} km.</b> Over the flight the attitudes differ by at most {g(f['turn'])} rad and the paths by at most {g(f['path'])} m, after removing the offset of {g(f['offset'])} m between the two starts (tier B pitches the airframe about its own centre of mass, not the aircraft's). The trims agree to {g(abs(f['trim_b']['thrust'] / ta['thrust'] - 1))} in thrust.</div>
  <p>The difference is the flaps' inertia: a flap of 2.6 kg turning about its hinge moves the assembly's centre of mass by a fraction of a millimetre, and the phugoid and the spiral propagate that small offset over the minute. So for the flight of the whole aircraft, tier A is sufficient. Tier B is needed when the question concerns the control surfaces themselves.</p>

  <h2>8. Benefits and demerits</h2>
  <div class="pros-cons">
    <div><h3>Benefits</h3><ul>
      <li>The whole flight, from trim to the response to every control, at {g(f['elapsed_a'] / f['duration'])} s of elapsed time per second flown.</li>
      <li>The classical modes appear without being put in: the phugoid, the short period, the spiral.</li>
      <li>An exact energy account: the work-energy defect is about \\(10^{{-8}}\\) of the work moved.</li>
      <li>The loss of a part in flight, a stretch of wing or of a control surface, can be flown.</li>
      <li>The trim's multipliers value each law in thrust.</li></ul></div>
    <div><h3>Demerits</h3><ul>
      <li>No hinge moments and no servo work: a control is obeyed instantly and at no cost.</li>
      <li>Strip theory ignores the downwash between strips and between the wing and the tail.</li>
      <li>Steady aerodynamics: no stall, no unsteady lift, no compressibility.</li>
      <li>No pilot or autopilot: an unstable mode, such as this aircraft's spiral, simply grows.</li>
      <li>A constant thrust: no propeller, no engine model.</li></ul></div>
  </div>

  <h2>9. Fly it</h2>
  {fly('Flight Simulator A', 'flight_a', urls['control_flight'], 'Flight Simulator')}

  <h2>10. What this suggests</h2>
  <p>One rigid body reproduces the flight of this aircraft to a few millimetres over a minute, at a fraction of the cost of the five-body model, and with an exact energy account. It is the right simulator for performance, stability and control response, and for incidents. Its limits are those of its aerodynamics, not of its mechanics.</p>
  <p>Open questions remain:</p>
  <ul>
    <li><b>A pilot.</b> A feedback law on the controls would hold a turn or a height and expose the handling qualities instead of the bare modes.</li>
    <li><b>Downwash.</b> A lifting-line or vortex-lattice correction of the strips would bring the tail's angle of attack closer to the real one.</li>
    <li><b>The edges of the envelope.</b> A stall model would let the simulator fly the manoeuvres where accidents happen.</li>
  </ul>

  <hr>
  <details>
    <summary>How the numbers were computed</summary>
    <p class="note">The program is <code>flight_dynamics</code> with the entry <code>bodies = one</code>, served as <code>flight_a</code>. The flight is marched by the diagonally implicit Runge–Kutta method of order 4, the first instant by that of order 2, at 20 steps a second; each step is one block solved by Newton's method, the tying rows eliminated and the rest by a dense LU factorization, to a relative tolerance of \\(10^{{-12}}\\) of the block's first residual. The trim is found by the library's design iteration on the first two steps. The records hold at most 601 instants, at a stride. The work of the load is integrated by the march itself as an unknown, so that the work-energy defect measures the march's consistency, not a quadrature error; the energy's rounding, {g(ba['energy_rounding'])} J, is the scale below which the defect means nothing. The phugoid period is the mean spacing of the height's lows after the elevator pulse, and is disturbed by the aileron pulse at 20 s. The elapsed times were measured on one processor of the machine behind the service. These are measurements of one flight of the default aircraft, not proofs.</p>
  </details>
"""
    return body, 5


# ---------------------------------------------------------------------------------------------------------
# Flight Simulator B
# ---------------------------------------------------------------------------------------------------------

def flight_b_body(a, b, urls, charts, fly):
    g = _sn().g
    f = aircraft_facts(a, b)
    ta, tb, bb = f['trim_a'], f['trim_b'], f['bal_b']
    url_a = urls.get('flight_a', '#')
    body = f"""
  <header>
    <div class="kicker">A simulator note · fixed-wing aircraft · tier B, rigid parts on hinges</div>
    <h1>Flight Simulator B</h1>
    <p class="lede">What changes when an aircraft's control surfaces are bodies of their own? This simulator flies the same light aircraft as <a href="{url_a}">Flight Simulator A</a>, but with each aileron, the elevator and the rudder a rigid body on a hinge, turned by a servo against the air. This note describes the five bodies, what the servos cost, what one recorded flight shows beside tier A, and what the extra fidelity buys.</p>
  </header>

  <h2>1. Five bodies on four hinges</h2>
  <p>A control surface is the stretch of a lifting surface behind its hinge. Its chord follows from its effectiveness: by thin-airfoil theory, a flap of a given chord changes the section's lift by a known fraction of a whole-section turn, so the effectiveness the aircraft is designed with fixes how much of the surface is the flap. The simulator cuts that stretch out of the NURBS surface and makes it a body: 0.813 kg for each aileron, 2.553 kg for the elevator and 1.209 kg for the rudder. The <b>airframe</b> is the aircraft less these four parts, 606.1 kg.</p>
  <p>Each part is joined to the airframe by a <b>revolute joint</b> along its hinge: five conditions that allow only a turn about the hinge axis. Each body has the coordinates of tier A, three displacements and four Euler parameters, so the five bodies have 35 coordinates, with five norm laws and twenty joint conditions.</p>
  <div class="finding"><b>The parts recompose the aircraft.</b> At no deflection, the airframe and its four parts reproduce the aircraft's mass to \\(1.1\\times10^{{-13}}\\) kg, its centre of mass to \\(6\\times10^{{-17}}\\) m and its inertia to \\(9.1\\times10^{{-13}}\\) kg m², as the program measures before it flies. The two tiers are the same aircraft cut differently.</div>

  <h2>2. The servo is a law</h2>
  <p>At tier A a deflection is simply commanded. At tier B something must turn the flap. The simulator states the servo as one more condition on the hinge: the relative turn \\(\\theta\\) of the flap equals the command \\(\\delta\\), written as</p>
  \\[ \\sin\\frac{{\\theta}}{{2}} = \\sin\\frac{{\\delta}}{{2}} \\]
  <p>so that it reads the Euler parameters directly. Its multiplier \\(\\lambda\\) is the reaction that enforces it, and gives the <b>hinge moment</b> \\(\\tfrac12\\lambda\\cos(\\delta/2)\\). The servo's power, that moment times the deflection's rate, joins the work of the load in the energy account, so the check of tier A,</p>
  \\[ E(t) - E(0) = W_{{\\text{{air}}}}(t) + W_{{\\text{{engine}}}}(t) + W_{{\\text{{servos}}}}(t), \\]
  <p>still applies, now with the servos as a third source of work. The air's lift on each flap is its share of the lift of the strips its control deflects, again by thin-airfoil theory; the airframe bears the rest.</p>

  <h2>3. What stays the same</h2>
  <p>The shape, the strip theory of the air, the engine, and the trim are those of tier A. The trim's laws read the airframe's acceleration instead of the aircraft's. I expected the trims to agree closely, since the flaps are small; they agree to {g(abs(tb['pitch'] / ta['pitch'] - 1))} in pitch, {g(abs(tb['elevator'] / ta['elevator'] - 1))} in elevator deflection and {g(abs(tb['thrust'] / ta['thrust'] - 1))} in thrust. One difference is deliberate: tier B pitches the airframe about its own centre of mass, so the assembly starts {g(f['offset'])} m away from tier A's aircraft, an offset that uniform gravity translates with the whole flight.</p>

  <h2>4. A recorded flight beside tier A</h2>
  <p>The flight is that of Flight Simulator A: from the trim at 50 m/s, the elevator pulsed by 0.05 rad at 5 s for 2 s, the ailerons by 0.05 rad at 20 s for 2 s, {g(f['duration'], 2)} s in 1200 steps. I expected the two tiers to fly the same path, since only the flaps' inertia and their servos are new, and the difference to grow with the deflection.</p>
  <figure class="wide">
    {charts}
    <figcaption><span class="tb">Tier B</span> (dashed) and <span class="ta">tier A</span> (solid) under the same inputs. A flight flown with the panel of section 8 is added in green. Hover for values.</figcaption>
  </figure>
  <div class="finding"><b>The tiers fly the same path to within {g(f['path'] * 100, 2)} cm over {g(f['distance'] / 1000, 2)} km.</b> The attitudes differ by at most {g(f['turn'])} rad and the paths by at most {g(f['path'])} m, beyond the offset at the start. The second expectation is the program's own measurement: under the elevator pulse alone, and then under half of it, the difference halves with the deflection. It is the flap's first moment about its hinge times its turn, linear in the deflection.</div>
  <div class="finding"><b>The servo pays for the deflection.</b> On the default aircraft the air's moment about the elevator's hinge is −4.58 N m at the trim and reaches 9.30 N m in a 0.05 rad pulse; the elevator's servo does up to 0.196 J of work at up to 0.881 W. These are the numbers a servo is sized from, and tier A cannot give them. The program prints them; it does not yet record them, so this page cannot draw them.</div>
  <div class="finding"><b>The energy account still closes.</b> The work-energy defect is {g(bb['theorem_defect'])} J over the flight against {g(bb['gross_supply'] / 1000)} kJ of work moved, with the servos' work among the sources; at tier A it is {g(f['bal_a']['theorem_defect'])} J. Both defects arise while the controls move.</div>

  <h2>5. What it costs</h2>
  <p>Each step solves 1656 equations instead of tier A's 312: five bodies instead of one, and the hinges' conditions. The recorded flight took {g(f['elapsed_b'], 3)} s of elapsed time against {g(f['elapsed_a'], 2)} s at tier A, {g(f['elapsed_b'] / f['elapsed_a'], 2)} times as long, about {g(f['elapsed_b'] / f['duration'])} s per second flown.</p>

  <h2>6. Benefits and demerits</h2>
  <div class="pros-cons">
    <div><h3>Benefits</h3><ul>
      <li>Hinge moments and the servos' work and power: the loads a control system is designed for.</li>
      <li>The flaps' inertia: a moving control surface pushes back on the airframe.</li>
      <li>The same aircraft as tier A, recomposed to \\(10^{{-13}}\\), so a difference between the tiers is the physics of the hinges and nothing else.</li>
      <li>The energy account includes the servos.</li></ul></div>
    <div><h3>Demerits</h3><ul>
      <li>{g(f['elapsed_b'] / f['elapsed_a'], 2)} times the elapsed time of tier A for a flight that differs by about a centimetre.</li>
      <li>The servo is ideal: it follows its command exactly, with no lag, limit or compliance.</li>
      <li>Incidents, the loss of a part, are flown at one body only.</li>
      <li>The hinge moments are printed, not yet recorded.</li>
      <li>The aerodynamics are tier A's: strip theory, steady, no stall.</li></ul></div>
  </div>

  <h2>7. What this suggests</h2>
  <p>For the path and attitude of the aircraft, tier B confirms tier A rather than improving on it: the flaps are too light to matter to the whole. Its value lies in the hinges. It addresses the questions a control-system designer asks — how hard the servo must push, how much work it does, how the flap's inertia couples to the airframe — and it is the step toward flexible surfaces, where the parts begin to matter to the whole.</p>
  <p>Open questions remain:</p>
  <ul>
    <li><b>A real servo.</b> A first-order lag and a rate limit in place of the exact condition would expose the delay a pilot feels.</li>
    <li><b>The records.</b> Recording the hinge moments and the servos' power at each instant would let this page draw them.</li>
    <li><b>Incidents at tier B.</b> Losing a flap while it is a body of its own is a natural test of the joints.</li>
  </ul>

  <h2>8. Fly it</h2>
  {fly('Flight Simulator B', 'flight_b', urls['control_flight'], 'Flight Simulator')}

  <hr>
  <details>
    <summary>How the numbers were computed</summary>
    <p class="note">The program is <code>flight_dynamics</code> with the entry <code>bodies = parts</code>, served as <code>flight_b</code>. The march, the Newton solves and the trim are those of Flight Simulator A: the diagonally implicit Runge–Kutta method of order 4 at 20 steps a second, each step a block solved to \\(10^{{-12}}\\) of its first residual. The recomposition of the parts, the hinge moments and the servos' work and power, and the halving of the difference with the deflection are quoted from the measurements in the program's own header, made on the default aircraft over 60 s; the trims, the tiers' differences, the energy account and the elapsed times are computed from the two recorded flights of this page. The path difference is taken after subtracting the offset between the two starts. These are measurements of one flight of the default aircraft, not proofs.</p>
  </details>
"""
    return body, 4


# ---------------------------------------------------------------------------------------------------------
# Satellite Simulator A
# ---------------------------------------------------------------------------------------------------------

def satellite_a_body(a, b, urls, charts, fly):
    g = _sn().g
    f = spacecraft_facts(a, b)
    I = f['inertia']
    ba = f['bal_a']
    url_b = urls.get('satellite_b', '#')
    body = f"""
  <header>
    <div class="kicker">A simulator note · spacecraft in low orbit · tier A, one rigid body</div>
    <h1>Satellite Simulator A</h1>
    <p class="lede">Can a spacecraft with spinning reaction wheels be flown as one rigid body? This simulator flies a small satellite in low Earth orbit as a single body, its wheels reduced to their mass, their inertia and the angular momentum their motors give them. This note describes what it models, how a flight is set up, what one recorded flight shows beside the model with the wheels as bodies of their own, and where the simplification stops being adequate.</p>
  </header>

  <h2>1. A body in orbit</h2>
  <p>The spacecraft is a bus, a tube of NURBS circles, with two solar panels, sheets of NURBS control points, and point masses, the first its thruster. Its mass, centre of mass and inertia are integrals over these shapes: {g(f['mass'], 4)} kg, with moments of inertia of {g(I[0], 4)}, {g(I[4], 3)} and {g(I[8], 3)} kg m² about its axes x, y and z. As in the flight simulators, its motion is the displacement of its centre of mass and four Euler parameters, in axes fixed at the Earth's centre that do not turn with the Earth.</p>
  <p>The motion follows from the stationarity of its kinetic energy less its potential energy in the Earth's gravity, with the virtual work of the loads that have no potential: the drag of the thin air, the torques of its torquers, and the thrust of a burn. The potential is taken to second order: the Earth's mass, its oblateness \\(J_2\\), and the <b>gravity gradient</b>, the small difference of gravity across the spacecraft that turns a long body toward the Earth. No torque is written separately for it; it follows from the potential.</p>

  <h2>2. The wheels at tier A</h2>
  <p>A reaction wheel is a flywheel driven by a motor fixed to the bus. When the motor turns the wheel one way, the bus turns the other, and the total angular momentum does not change. At tier A the wheel is not a body. Its mass and moments join the spacecraft's, and its angular momentum about its axis, \\(h\\), is a field of its own whose rate is the motor's torque, \\(\\dot h = \\tau\\). The bus feels the motor as a load, \\(-\\tau\\) about the axis, and the wheel's momentum as a gyroscopic term. The wheel's speed relative to the bus is recovered afterwards from \\(h\\), as \\(h/I_a - e\\cdot\\omega\\).</p>
  <div class="tree">
    <div class="clan a"><h3><span class="ta">Tier A</span>, this simulator</h3><ul>
      <li>one rigid body; each wheel a momentum \\(h\\) with \\(\\dot h = \\tau\\)</li>
      <li>the wheel's spin is never resolved in time</li>
      <li>steps limited by the orbit and the attitude, not by the wheels</li></ul></div>
    <div class="clan b"><h3><span class="tb">Tier B</span></h3><ul>
      <li>the bus and three wheels, each on a revolute joint</li>
      <li>the motor's torque acts on both bodies by virtual work</li>
      <li>the spin is resolved through an equivalent wheel</li></ul></div>
  </div>

  <h2>3. The start and the trim</h2>
  <p>A flight starts on the orbit of the classical elements stated: the perigee's altitude, the eccentricity, the inclination, the node, the perigee's argument and the true anomaly. The attitude starts either pointing at the Earth, turning with the local vertical once per orbit, or fixed among the stars. When pointing at the Earth, the simulator can trim it: find either the constant torquer torques or the attitude at which the gravity gradient, the air's moment and the gyroscopic moments balance, so that nothing accelerates at the start. This is the same optimization as an aircraft's trim, with three laws and three unknowns.</p>

  <h2>4. A recorded flight</h2>
  <p>The recorded flight starts at {g(f['altitude'], 3)} km, fixed among the stars, with no air, so that nothing but gravity and the wheel acts. The wheel about z is driven with a torque of 0.05 N m from 20 s for 40 s, rising and falling as \\(\\sin^2\\), and the spacecraft flies {g(f['duration'], 3)} s in {f['steps']} steps.</p>
  <p>I expected the bus to turn about z opposite to the wheel and to stop turning when the motor stops, its rate then fixed by the conservation of angular momentum: the wheel's momentum \\(h\\) over the moment of inertia of the rest. I expected the same flight at tier B to agree closely, since tier B differs only in resolving the wheel as a body.</p>
  <figure class="wide">
    {charts}
    <figcaption>The recorded flight at <span class="ta">tier A</span> (solid) and at <span class="tb">tier B</span> (dashed), the same inputs. A flight flown with the panel of section 7 is added in green. Hover for values.</figcaption>
  </figure>
  <div class="finding"><b>The bus turns as momentum demands.</b> The motor's impulse is its torque's mean over the pulse, half its amplitude, times its length: {g(f['impulse'], 3)} N m s. It leaves the wheel spinning at {g(f['wheel_end'], 4)} rpm relative to the bus and the bus turning the other way at {g(f['rate_after'], 4)} rad/s at {g(f['t_after'], 2)} s, against {g(f['rate_pred'], 4)} rad/s from the impulse over the bus's moment about z. By the end the bus has turned {g(f['turn_end'])}° from its start; its rate drifts slowly in the gravity gradient, to {g(f['rate_end'], 4)} rad/s at {g(f['duration'], 3)} s.</div>
  <div class="finding"><b>The tiers agree to the digits the records hold.</b> The attitudes of the two tiers differ by at most {g(f['turn'])} rad and their orbits by at most {g(f['path'] * 1000, 2)} mm. At the end the wheel's speed is {g(f['wheel_end'], 6)} rpm at tier A and {g(f['wheel_end_b'], 6)} rpm at tier B.</div>
  <div class="finding"><b>The energy account closes to the rounding of the energy itself.</b> The wheel's motor is the only source of work, {g(ba['gross_supply'], 3)} J over the flight. The work-energy defect is {g(ba['theorem_defect'])} J, below the {g(ba['energy_rounding'])} J to which an orbital energy of the order of \\(10^{{10}}\\) J can be represented at all.</div>

  <h2>5. What it costs</h2>
  <p>The recorded flight took {g(f['elapsed_a'], 2)} s of elapsed time at tier A and {g(f['elapsed_b'], 2)} s at tier B. Because tier A never resolves the wheel's spin, its step is chosen by the orbit and the attitude alone; at tier B a fast wheel limits the step, which the simulator relieves with an equivalent wheel (see <a href="{url_b}">Satellite Simulator B</a>).</p>

  <h2>6. Benefits and demerits</h2>
  <div class="pros-cons">
    <div><h3>Benefits</h3><ul>
      <li>The attitude and the orbit of the whole spacecraft, wheels included, with the wheels' momentum exact.</li>
      <li>No step limit from the wheels' spin, however fast they turn.</li>
      <li>Gravity to second order, the gravity gradient included without a separate torque.</li>
      <li>The trim, the incidents (a lost panel, a failed or stuck control, a failed wheel) and a storm in the upper atmosphere.</li>
      <li>An exact energy account.</li></ul></div>
    <div><h3>Demerits</h3><ul>
      <li>A wheel's imbalance, wobble or bearing friction cannot be represented: the wheel is only its momentum.</li>
      <li>The reaction at the wheel's axle is not computed.</li>
      <li>The spacecraft is rigid: the panels do not flex.</li>
      <li>The atmosphere is exponential and turns with the Earth: no solar activity, no winds.</li>
      <li>No attitude controller: the wheels follow their stated pulses.</li></ul></div>
  </div>

  <h2>7. Fly it</h2>
  {fly('Satellite Simulator A', 'satellite_a', urls['control_satellite'], 'Satellite Simulator')}

  <h2>8. What this suggests</h2>
  <p>For the attitude and the orbit, one rigid body with the wheels' momenta reproduces the spacecraft with the wheels as bodies, at no cost in accuracy that this flight can detect. It is the simulator for mission questions: pointing, momentum management, decay, incidents. The wheels need to be bodies only when the wheel itself is the subject.</p>
  <p>Open questions remain:</p>
  <ul>
    <li><b>A controller.</b> A pointing law that drives the wheels would close the loop that the stated pulses leave open.</li>
    <li><b>Momentum dumping.</b> The torquers unloading the wheels over an orbit is the natural next mission.</li>
    <li><b>Flexible panels.</b> A third tier with flexible panels would show when their vibration disturbs the pointing.</li>
  </ul>

  <hr>
  <details>
    <summary>How the numbers were computed</summary>
    <p class="note">The program is <code>satellite_dynamics</code> with the entry <code>bodies = one</code>, served as <code>satellite_a</code>. The flight is marched by the diagonally implicit Runge–Kutta method of order 4, the first instant by that of order 2; each step is one block solved by Newton's method, the tying rows eliminated and the rest by a dense LU factorization. The recorded flight has no air, a spherical Earth (no \\(J_2\\)) and no trim, so that the wheel alone acts. The bus's rates are in its own axes; the wheel's speed is relative to the bus. The work of the load is integrated by the march as an unknown, so that the defect measures the march's consistency. The elapsed times were measured on one processor. These are measurements of one flight of the default spacecraft, not proofs.</p>
  </details>
"""
    return body, 4


# ---------------------------------------------------------------------------------------------------------
# Satellite Simulator B
# ---------------------------------------------------------------------------------------------------------

def satellite_b_body(a, b, urls, charts, fly):
    g = _sn().g
    f = spacecraft_facts(a, b)
    bb = f['bal_b']
    url_a = urls.get('satellite_a', '#')
    body = f"""
  <header>
    <div class="kicker">A simulator note · spacecraft in low orbit · tier B, wheels on axles</div>
    <h1>Satellite Simulator B</h1>
    <p class="lede">What does it take to fly a spacecraft's reaction wheels as bodies of their own? This simulator flies the same satellite as <a href="{url_a}">Satellite Simulator A</a>, but with each of its three wheels a rigid body on an axle fixed to the bus. A wheel spins thousands of times faster than the bus turns, and that difference of scales is the main difficulty. This note describes how the simulator meets it, what one recorded flight shows beside tier A, and what the extra fidelity buys.</p>
  </header>

  <h2>1. The bus and three wheels</h2>
  <p>The bus with its panels and point masses is the body of tier A, less the wheels. Each wheel, along the bus's x, y or z axis, is a rigid body of 4 kg with an axial moment of 0.08 kg m² and a transverse moment of 0.04 kg m², joined to the bus by a <b>revolute joint</b>: five conditions that leave only the spin about the axle. The motor's torque acts on the wheel one way and on the bus the other, by virtual work on both, so the momentum they exchange is exactly conserved by construction.</p>

  <h2>2. The difficulty: a wheel spins too fast to follow</h2>
  <p>A wheel at its limit of 6000 rpm turns 100 times a second. Following that spin with a step of a second would need hundreds of steps per second, while the bus turns by a fraction of a degree. The simulator does not follow it. It replaces each wheel by its <b>equivalent wheel</b>: an axial moment \\(k\\) times larger and a spin \\(k\\) times slower, so the angular momentum \\(h = k I_a \\cdot \\Omega/k\\) and therefore the bus's motion are exactly those of the real wheel. The factor \\(k\\) is the least that brings the fastest speed the flight can reach down to 0.05 rad a step. The real wheel's speed, energy and motor power are then recovered from its momentum,</p>
  \\[ \\Omega = \\frac{{h}}{{I_a}} - e\\cdot\\omega_{{\\text{{bus}}}}, \\qquad E = E_{{\\text{{march}}}} + \\sum \\tfrac12 k(k-1) I_a (e\\cdot\\omega_w)^2 . \\]
  <div class="finding"><b>The equivalent wheel changes nothing the bus can feel.</b> The bus moves exactly as with the real wheel, because only the wheel's momentum reaches it. In the recorded flight below the wheel reaches {g(f['wheel_end_b'], 4)} rpm, and a step of 1 s admits 0.05 rad of spin, so the simulator chose the scale {g(f['wheel_scale'], 3)}. The program's own measurements show the cost of choosing \\(k\\) badly: a scale taken from the wheels' limit, \\(7.5\\times10^{{5}}\\) at 6000 rpm, made a block fail at 60 s and moved the bus's attitude by \\(3\\times10^{{-2}}\\) rad, whereas the least scale the flight admits, near 1 for idle wheels, flies it without refinement.</div>

  <h2>3. When a step fails</h2>
  <p>If Newton's method does not converge on a step, the simulator does not stop. It flies the phase again from its start with each step divided into 2, then 4, then 8, with the instants of the records and of the incidents unchanged. A phase refined this way equals the phase flown directly at the finer step to the last digit, as the program measures on an untrimmed flight at 210 km.</p>

  <h2>4. A recorded flight beside tier A</h2>
  <p>The flight is that of Satellite Simulator A: at {g(f['altitude'], 3)} km, fixed among the stars, with no air, the wheel about z driven with 0.05 N m from 20 s for 40 s, {g(f['duration'], 3)} s in {f['steps']} steps. I expected the bus to turn opposite to the wheel exactly as at tier A, since only the wheel's momentum reaches the bus at either tier.</p>
  <figure class="wide">
    {charts}
    <figcaption><span class="tb">Tier B</span> (dashed) and <span class="ta">tier A</span> (solid) under the same inputs. A flight flown with the panel of section 7 is added in green. Hover for values.</figcaption>
  </figure>
  <div class="finding"><b>The expectation was confirmed.</b> The attitudes of the two tiers differ by at most {g(f['turn'])} rad and their orbits by at most {g(f['path'] * 1000, 2)} mm. The wheel ends at {g(f['wheel_end_b'], 6)} rpm relative to the bus, against {g(f['wheel_end'], 6)} rpm at tier A.</div>
  <div class="finding"><b>The energy account closes with the wheels as bodies.</b> The work-energy defect is {g(bb['theorem_defect'])} J over the flight, against {g(bb['gross_supply'], 3)} J of work done by the motor, with the energy of the spin recovered from the equivalent wheel. That is about {g(bb['theorem_defect'] / bb['energy_rounding'], 2)} times the rounding of the orbital energy, and {g(bb['theorem_defect'] / f['bal_a']['theorem_defect'], 2)} times the defect at tier A.</div>

  <h2>5. What it costs</h2>
  <p>The recorded flight took {g(f['elapsed_b'], 3)} s of elapsed time against {g(f['elapsed_a'], 2)} s at tier A, {g(f['elapsed_b'] / f['elapsed_a'], 2)} times as long. Each step solves the equations of four bodies and three joints instead of one body.</p>

  <h2>6. Benefits and demerits</h2>
  <div class="pros-cons">
    <div><h3>Benefits</h3><ul>
      <li>The wheels as bodies: the reactions at their axles and the gyroscopic coupling are computed, not assumed.</li>
      <li>The momentum exchanged by each motor is conserved by construction.</li>
      <li>The equivalent wheel removes the step limit of a fast spin without changing the bus's motion.</li>
      <li>A failed step is refined automatically, to the same result as a finer step.</li>
      <li>The same missions, trims, incidents and storms as tier A, and an exact energy account.</li></ul></div>
    <div><h3>Demerits</h3><ul>
      <li>More elapsed time than tier A for the same attitude.</li>
      <li>The wheel's own spin is not resolved: its speed is recovered from its momentum, accurate only while the wheel stays within its limit.</li>
      <li>The wheels are balanced and frictionless: no wobble, no bearing torque.</li>
      <li>The panels are rigid, the atmosphere exponential, and no controller drives the wheels.</li></ul></div>
  </div>

  <h2>7. Fly it</h2>
  {fly('Satellite Simulator B', 'satellite_b', urls['control_satellite'], 'Satellite Simulator')}

  <h2>8. What this suggests</h2>
  <p>For the attitude of the spacecraft, tier B confirms tier A. Its value lies at the axles: the reactions there, a wheel that fails or spins free, and the path toward wheels with imbalance and friction, where the wheel stops being only its momentum. The equivalent wheel is what makes that path affordable.</p>
  <p>Open questions remain:</p>
  <ul>
    <li><b>Imperfect wheels.</b> A static and dynamic imbalance would make the wheel a source of jitter that only this tier can represent.</li>
    <li><b>Bearing friction.</b> A friction torque at each axle would drain the wheels and turn the bus slowly.</li>
    <li><b>The axle reactions in the records.</b> Recording them would let this page draw the loads a wheel's mount must bear.</li>
  </ul>

  <hr>
  <details>
    <summary>How the numbers were computed</summary>
    <p class="note">The program is <code>satellite_dynamics</code> with the entry <code>bodies = parts</code>, served as <code>satellite_b</code>. The march and the solves are those of Satellite Simulator A. The equivalent wheel's scale, the refinement and the failure at the scale taken from the wheels' limit are quoted from the measurements in the program's own header; the tiers' differences, the energy account and the elapsed times are computed from the two recorded flights of this page. The bus's rates are in its own axes; the wheel's speed is relative to the bus. The elapsed times were measured on one processor. These are measurements of one flight of the default spacecraft, not proofs.</p>
  </details>
"""
    return body, 4
