"""Decompose the baseline's shortfall W_nc(T) from the flight records (trapezoid on the 10 s records).

shortfall.py FLIGHT_DIR NOBURN_DIR: I_b v_p, the impulsive estimate of the thrust's work; the integral of
f |v|, the work had the thrust been along the velocity at each instant (the loss against I_b v_p is
that of the finite duration, the burn's speed below v_p); the integral of f e_x . v, the thrust's work
(the further loss is that of the misalignment of e_x with v); and the change of the drag work.
"""
import sys, json
import numpy as np


def body_x(q):
    q0, q1, q2, q3 = q
    return np.array([q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 + q0*q3), 2*(q1*q3 - q0*q2)])


def load(run):
    rec = [json.loads(l) for l in open(f'{run}/satellite_dynamics.jsonl')]
    return rec[0], [r for r in rec if r['record'] == 'instant'], [r for r in rec if r['record'] == 'balance'][-1]


setup, inst, bal = load(sys.argv[1])
_, inst0, bal0 = load(sys.argv[2])
base = json.load(open(f'{sys.argv[2]}/baseline.json'))
F_b, t_s, dt = setup['burn'][0]
t = np.array([r['t'] for r in inst]); V = np.array([r['velocity'] for r in inst])
ex = np.array([body_x(r['euler']) for r in inst])
f = F_b * np.sin(np.pi * np.clip((t - t_s) / dt, 0, 1)) ** 2
fine = np.linspace(t_s, t_s + dt, 4001)
speed = np.interp(fine, t, np.linalg.norm(V, axis=1)); along = np.interp(fine, t, np.einsum('ij,ij->i', ex, V))
f_fine = F_b * np.sin(np.pi * (fine - t_s) / dt) ** 2
I = np.trapz(f_fine, fine)
W_speed = np.trapz(f_fine * speed, fine); W_along = np.trapz(f_fine * along, fine)
P_T = f * np.einsum('ij,ij->i', ex, V)
W_D_burn = np.trapz(np.array([r['power'] for r in inst]) - P_T, t)
print(f"I_b v_p                          {base['I_b'] * base['v_p']:.4f} J")
print(f"impulse of the pulse (quadrature) {I:.9f} N s against I_b {base['I_b']:.9f}")
print(f"integral f |v|                   {W_speed:.4f} J   loss of the finite duration {base['I_b'] * base['v_p'] - W_speed:.4f} J")
print(f"integral f e_x.v                 {W_along:.4f} J   loss of the misalignment    {W_speed - W_along:.4f} J")
print(f"drag work with the burn          {W_D_burn:.4f} J, without {np.trapz([r['power'] for r in inst0], [r['t'] for r in inst0]):.4f} J (record trapezoid)")
print(f"W_nc(T) of the flight (supplied) {bal['supplied']:.6f} J; without the burn {bal0['supplied']:.6f} J")
