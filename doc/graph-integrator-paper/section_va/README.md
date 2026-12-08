Section V.A, "Flexible Rotor Blade in Hover", of the paper "Graph Structured Time Integration and Sensitivity
Analysis for Physics Constrained Design Optimizations" (artifact 5275f122-6ccc-44ba-9e49-cec92b50363e,
https://claude.ai/artifact/BBbGUL4U9T9tG17x9g73uF), as published in version 1796725465-d844 on 8 December 2026,
with the runs and scripts its numbers and figures come from.

To merge it into a page built from other sources:

- va_section.html: the section exactly as served, from `<h3>A. Flexible Rotor Blade in Hover</h3>` to just before
  `<h3>B. Orbit-Maintenance Burn of a Spacecraft</h3>`, its mathematics already rendered by KaTeX (HTML output).
- va_section.src.html: the same with the mathematics as `$...$` and `$$...$$`; rendered by a KaTeX script of the
  form `s.replace(/\$\$([\s\S]+?)\$\$/g, display)` then `s.replace(/\$([^$]+)\$/g, inline)`, with
  `katex.renderToString(tex, {output: 'html', throwOnError: true})`.
- figures/: figR2.svg (Fig. 19, which the section fetches as `figures/figR2.svg?v=2`), rotor_fan_designs.png
  (Fig. 20) and rotor_fields.png (Fig. 21), served at figures/ beside index.html.

The published version changed four things outside the section, which a page rebuilt from other sources must
keep:

1. Table 3, the row of the rotor (table3_rotor_row.html):
   `<tr><td>Flexible rotor blade</td><td>Thickness and chord of 8 strips</td><td>Chained DIRK(2), BDF(2) and
   DIRK(2)</td><td>Gradient</td></tr>`.
2. Ref. [42], the last entry of the references (ref42.html): Boopathy, K., and Kennedy, G. J., "Parallel Finite
   Element Framework for Rotorcraft Multibody Dynamics and Discrete Adjoint Sensitivities," AIAA Journal, Vol.
   57, No. 8, 2019, pp. 3159-3172, https://doi.org/10.2514/1.J056585. Section V.A cites it with Ref. [12].
3. Equations: Section V.A numbers its displays (24) to (31), so those of Section V.B run from (32) to (44), and
   every reference to them in Section V.B is shifted by 8 from the numbering before the section was written.
4. Figures and tables: Section V.A holds Figs. 19 to 21 and Tables 10 and 11, so the two figures of Section V.B
   are Figs. 22 and 23, cited in its text as "Figure 22" and "Figure 23".

The served page also holds figures/rotor_fan.png and figures/rotor_setup.png, which no section reads.

The numbers:

- runs/opt_d: the optimization (study = optimization, thickness and chord of 8 strips, the blade element theory
  in the three maneuvers, ks_bound = 0.5, pitch = 3, thrust = 617.6, the chain dirk 2 / bdf 2 / dirk 2 in thirds
  of a revolution at 36 steps): 15 design iterates in 3 h 57 min, converged at the 14th. Its design iterates
  (`design iterate` and `design iteration` lines of log.txt) give the history, Table 10 and the multipliers.
- runs/march_initial and runs/march_it14: study = physics at the initial and the converged design, with
  ks_bound = 0.5, for Table 11 and Fig. 21 (the functions, field and stress records).
- runs/fan_initial and runs/fan_it14: hover in vacuo with gravity, modes = yes, bdf 2 1 96, at 0.1 to 1.2 times
  109.12 rad/s, for Fig. 20; modes.jsonl keeps the setup and modes records of each run.
- The program is physics/rotorcraft-dynamics/rotorcraft_dynamics.f90 of the commit that adds this folder (the
  fractional revolutions of the intervals), on the library before the family test of continues_history; the
  optimization's functionals at the initial design are the same on both to ten digits.
- scripts/: draw_fields.py (Fig. 21: the largest von Mises stress over the yield, the elastic twist and the flap
  displacement along each blade), draw_fan.py (Fig. 20), final_march.sh, fan_sweep_parallel.sh and
  postprocess.sh. They name the scratchpad paths of the original runs. The records are gzipped; gunzip them first.
