import numpy as np
import cvxpy as cp

# ---------------- Parameters ----------------
mu = 3.986004418e14            # m^3/s^2
m = 12500.0                    # kg
J = np.diag([22e3, 48e3, 52e3])  # kg m^2
u_max = 400.0                  # N

# ---------------- Part 1: thruster geometry and input Jacobian ----------------
e1, e2, e3 = np.eye(3)
r_pod = [np.array([1.5, 1.8, 0.0]), np.array([1.5, 0.0, 1.8]),
         np.array([1.5, -1.8, 0.0]), np.array([1.5, 0.0, -1.8])]
# Force directions in each quad: [+b1, -b1, then the two tangential thrusters]
d_quad = [[e1, -e1,  e3, -e3],    # Q1: thrusters 1-4
          [e1, -e1, -e2,  e2],    # Q2: thrusters 5-8
          [e1, -e1, -e3,  e3],    # Q3: thrusters 9-12
          [e1, -e1,  e2, -e2]]    # Q4: thrusters 13-16
r = np.column_stack([r_pod[k] for k in range(4) for _ in range(4)])   # 3 x 16
d = np.column_stack([v for k in range(4) for v in d_quad[k]])          # 3 x 16
B = np.vstack([d, np.cross(r, d, axis=0)])                             # 6 x 16

# ---------------- Quaternion utilities (scalar-first, Hamilton product) ----------------
def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])

def L(a):  # left-multiplication matrix: a (x) p = L(a) p
    s, v = a[0], a[1:]
    return np.block([[np.array([[s]]), -v[None, :]],
                     [v[:, None], s*np.eye(3) + skew(v)]])

H = np.vstack([np.zeros(3), np.eye(3)])   # embeds a 3-vector as a pure quaternion

def G(a):
    return L(a) @ H

def A(a):  # rotation matrix mapping B-frame to N-frame components
    s, v = a[0], a[1:]
    return (s**2 - v @ v)*np.eye(3) + 2*np.outer(v, v) + 2*s*skew(v)

# ---------------- Part 3(a): dynamics xdot = f(x, u) ----------------
def f(x, u):
    r, a, rdot, w = x[0:3], x[3:7], x[7:10], x[10:13]
    F, tau = B[:3] @ u, B[3:] @ u
    rddot = -mu*r/np.linalg.norm(r)**3 + A(a) @ F/m
    wdot = np.linalg.solve(J, tau - np.cross(w, J @ w))
    return np.concatenate([rdot, 0.5*G(a) @ w, rddot, wdot])

# ---------------- Part 3(b): fixed-step integrators ----------------
def normalize(x):
    x = x.copy()
    x[3:7] /= np.linalg.norm(x[3:7])
    return x

def euler_step(x, u, h):
    return normalize(x + h*f(x, u))

def midpoint_step(x, u, h):
    return normalize(x + h*f(x + 0.5*h*f(x, u), u))

# ---------------- Part 3(c)-(d): one orbit ----------------
r0 = 6797956.058
vc = np.sqrt(mu/r0)
inc = np.radians(51.64)
P = 2*np.pi*np.sqrt(r0**3/mu)
x0 = np.concatenate([[r0, 0, 0], [1, 0, 0, 0],
                     vc*np.array([0, np.cos(inc), np.sin(inc)]),
                     np.radians([1.0, 0.5, -0.5])])

def h_N(x):
    return A(x[3:7]) @ J @ x[10:13]

def one_orbit(step, h):
    K = int(round(P/h))
    x, u = x0.copy(), np.zeros(16)
    for _ in range(K):
        x = step(x, u, h)
    pos_err = np.linalg.norm(x[0:3] - x0[0:3])
    h_err = np.linalg.norm(h_N(x) - h_N(x0))/np.linalg.norm(h_N(x0))
    return K, pos_err, h_err

# ---------------- Part 4: thruster allocation ----------------
def allocate(w_des):
    u = cp.Variable(16)
    prob = cp.Problem(cp.Minimize(0.5*cp.sum_squares(u)),
                      [B @ u == w_des, u >= 0, u <= u_max])
    prob.solve()
    return prob.status, u.value

if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True, linewidth=160)
    print("B =\n", B + 0.0)
    print(f"P = {P:.6f} s, vc = {vc:.6f} m/s")
    for name, step, h in [("Euler 20 Hz", euler_step, 0.05),
                          ("Midpoint 20 Hz", midpoint_step, 0.05),
                          ("Euler 40 Hz", euler_step, 0.025)]:
        K, pe, he = one_orbit(step, h)
        print(f"{name:15s} K = {K:7d}  position error = {pe:.6g} m  h error = {he:.3e}")
    w1 = np.array([0, 200, 0, 0, 0, 0.0])
    w2 = np.array([300, 0, 0, 100, 0, 0.0])
    u_pinv = np.linalg.pinv(B) @ w1
    print("pinv u =", u_pinv + 0.0, " B u =", B @ u_pinv + 0.0)
    for w in (w1, w2):
        status, u = allocate(w)
        print(status, "u =", np.round(u, 3) + 0.0, " B u =", np.round(B @ u, 6) + 0.0,
              " min/max =", u.min().round(6), u.max().round(3))
    print("2*max(pinv,0) =", 2*np.maximum(u_pinv, 0))
