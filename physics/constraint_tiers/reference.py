"""The pendulum's state and tension at T by the angle, theta'' = -g sin theta, to 1e-14 (DOP853), for
constraint_tiers: x = sin theta, y = -cos theta, v = theta' (cos theta, sin theta), lam = theta'^2 + g cos theta."""
import numpy as np
from scipy.integrate import solve_ivp
T, g, th0 = 3.0, 1.0, 1.0
s = solve_ivp(lambda t, u: [u[1], -g * np.sin(u[0])], (0, T), [th0, 0.0], method='DOP853', rtol=2.3e-14, atol=1e-16)
th, w = s.y[:, -1]
print(repr(np.sin(th)), repr(-np.cos(th)), repr(w * np.cos(th)), repr(w * np.sin(th)), repr(w * w + g * np.cos(th)))
