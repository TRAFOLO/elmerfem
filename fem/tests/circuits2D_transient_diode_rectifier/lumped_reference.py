"""Lumped references for the circuit component tests of DEV-1457: nodal circuit, implicit
Euler as the tests, the coil as the inductance the field solver gives on the test mesh.
Every step solves EVERY combination of diode lines and takes the one whose solution lies on
its lines, so the result does not depend on how a solver iterates. Needs numpy."""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Callable

import numpy as np

L_COIL = 2.3957829546  # H, the 1000 turn coil on the 1381 mesh
BREAKDOWN, BLOCKING, CONDUCTING = -1, 0, 1
EDGE_SHIFT = 1.0e-6  # periods, as in the solver: an edge in a step's middle rounds one way


@dataclass
class Diode:
    vf: float = 0.7
    ron: float = 0.1
    roff: float = 1.0e5
    vz: float | None = None

    def states(self) -> list[int]:
        return [BLOCKING, CONDUCTING] + ([BREAKDOWN] if self.vz else [])

    def line(self, s: int) -> tuple[float, float]:
        """(r, v0) of V = r*I + v0."""
        if s == CONDUCTING:
            return self.ron, self.vf * (1.0 - self.ron / self.roff)
        if s == BREAKDOWN:
            return self.ron, -self.vz * (1.0 - self.ron / self.roff)
        return self.roff, 0.0

    def on_line(self, s: int, i: float, v: float, eps: float) -> bool:
        if s == CONDUCTING:
            return i >= (self.vf - eps) / self.roff
        if s == BREAKDOWN:
            return i <= (eps - self.vz) / self.roff
        return v <= self.vf + eps and (not self.vz or v >= -self.vz - eps)


@dataclass
class Net:
    """Branches (kind, a, b, value), I from node a to node b, V = pot(a) - pot(b), 0 is ground:
    'V' source value(t), 'R' resistance or r(t, dt), 'L' the coil's resistance, 'D' a Diode."""
    nodes: int
    branches: list[tuple[str, int, int, object]]

    def solve(self, t: float, dt: float, iold: np.ndarray, states: dict[int, int]) -> np.ndarray:
        """Rows (I, V) of every branch."""
        nn, nb = self.nodes - 1, len(self.branches)
        m, rhs = np.zeros((nn + nb, nn + nb)), np.zeros(nn + nb)
        for k, (kind, a, b, val) in enumerate(self.branches):
            row = nn + k
            for node, sign in ((a, 1.0), (b, -1.0)):
                if node:
                    m[node - 1, row] += sign  # Kirchhoff's current law
                    m[row, node - 1] += sign  # V - r*I = v0
            if kind == 'V':
                rhs[row] = val(t)
            elif kind == 'R':
                m[row, row] = -(val(t, dt) if callable(val) else val)
            elif kind == 'L':
                m[row, row], rhs[row] = -(val + L_COIL / dt), -L_COIL / dt * iold[k]
            else:
                r, rhs[row] = val.line(states[k])
                m[row, row] = -r
        x = np.linalg.solve(m, rhs)
        pot = np.concatenate(([0.0], x[:nn]))
        return np.array([(x[nn + k], pot[a] - pot[b]) for k, (_, a, b, _) in enumerate(self.branches)])

    def run(self, dt: float, nsteps: int) -> list[np.ndarray]:
        diodes = [k for k, br in enumerate(self.branches) if br[0] == 'D']
        iold, out = np.zeros(len(self.branches)), []
        for step in range(1, nsteps + 1):
            fits = []
            for combo in itertools.product(*[self.branches[k][3].states() for k in diodes]):
                states = dict(zip(diodes, combo))
                iv = self.solve(step * dt, dt, iold, states)
                eps = 1e-9 * max(1.0, np.abs(iv).max())
                if all(self.branches[k][3].on_line(states[k], *iv[k], eps) for k in diodes):
                    fits.append(iv)
            # Exactly one fit, or several with the same solution: a tie at a knee.
            assert fits and all(np.allclose(f, fits[0], rtol=1e-9, atol=1e-12) for f in fits), step
            iold = fits[0][:, 0]
            out.append(fits[0])
        return out


def switch(f: float, duty: float, phase: float, ron: float = 0.1, roff: float = 1.0e5) -> Callable:
    """r(t, dt): closed while the middle of the step lies in the on-time."""
    return lambda t, dt: ron if ((t - dt / 2) * f - phase / 360 + EDGE_SHIFT) % 1.0 < duty else roff


def report(test: str, out: list[np.ndarray], step: int, branch: int, what: str) -> float:
    value = out[step - 1][branch, ['current', 'voltage'].index(what)]
    print(f'{test:16s} step {step:4d}  {what} of branch {branch}  {value: .10e}')
    return value


def rectifier(diode: Diode) -> Net:
    """Source - coil - diode, the circuit of the rectifier and zener clamp tests."""
    sine = lambda t: 10.0 * math.sin(2.0 * math.pi * 0.2 * t)
    return Net(3, [('V', 1, 0, sine), ('L', 1, 2, 1.0), ('D', 2, 0, diode)])


if __name__ == '__main__':
    out = rectifier(Diode()).run(0.05, 175)
    for step, what in ((140, 'current'), (140, 'voltage'), (175, 'current')):
        report('diode_rectifier', out, step, 2, what)
    out = rectifier(Diode(vz=5.0)).run(0.05, 75)
    for step, what in ((30, 'current'), (75, 'current'), (75, 'voltage')):
        report('zener_clamp', out, step, 2, what)
    z = Diode(vz=5.0)
    out = Net(3, [('V', 1, 0, lambda t: 100.0 if t < 1.5 else -100.0), ('R', 1, 2, 1.0),
                  ('D', 2, 0, z)]).run(1.0, 2)
    for step, want in ((1, (100.0 - z.line(CONDUCTING)[1]) / (1.0 + z.ron)),
                       (2, -(100.0 + z.line(BREAKDOWN)[1]) / (1.0 + z.ron))):
        assert abs(report('zener_reversal', out, step, 2, 'current') / want - 1.0) < 1e-12

    dc = lambda t: 10.0
    out = Net(3, [('V', 1, 0, dc), ('L', 1, 2, 1.0), ('R', 2, 0, switch(0.2, 0.4, 90.0))]).run(0.05, 166)
    for step in (165, 166):
        report('switch_pwm', out, step, 1, 'current')
    buck = [('V', 1, 0, dc), ('R', 1, 2, switch(0.2, 0.4, 0.0)), ('L', 2, 0, 1.0), ('D', 0, 2, Diode())]
    out = Net(3, buck).run(0.1, 150)
    for step in (120, 150):
        report('buck', out, step, 2, 'current')
