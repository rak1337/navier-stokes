# arXiv submission form

- **Title:** A lagged halfway term makes central linear interpolation walls stable with flow in the two-relaxation-time lattice Boltzmann method
- **Authors:** Rakshak
- **Primary category:** physics.flu-dyn (Fluid Dynamics)
- **Cross-list:** physics.comp-ph (Computational Physics)
- **Comments:** 11 pages, 8 tables. Code: https://github.com/rak1337/navier-stokes
- **Licence:** the author's choice on the form; it cannot be changed afterwards.

## Abstract

arXiv allows 1,920 characters, so this is shorter than the abstract in the PDF.

Central linear interpolation (CLI) is the curved-wall rule of the two-relaxation-time (TRT) lattice Boltzmann method whose steady solution does not depend on the relaxation time $\tau$ at fixed magic parameter. At rest it supports a neutral staggered-momentum solution. We show that flow past a wall that the lattice cuts obliquely makes this mode grow, while flow along a wall aligned with the lattice does not. On a mirror-symmetric annulus the growth is second order in the flow speed, and degenerate perturbation theory of the one-step Jacobian predicts its rate to 0.1-4%; on a straight wall at slope 5/16 it is first order. In a random disk bed the mode stops plain CLI converging from about Re = 5 and makes it diverge from about Re = 20. We remove it by taking a fraction $\beta$ of the halfway bounce-back term from the previous time step. The change vanishes at a steady state, so CLI's steady solution and its $\tau$-independence are kept exactly, and it costs one stored value per wall link. A free-streaming reflection analysis gives the exact condition $\beta \le 4\min(q, 1-q)/(1+2q)$ for a wall link at cut fraction $q$. Near $\tau = 1/2$ the sound modes of a narrow gap set a second, viscous limit, whose threshold for wide gaps a balance of wall gain against bulk attenuation predicts to 0.1%. The default lag is damped at rest from $\tau = 0.5001$ to 32, with one exception that plain CLI shares, and with flow on curved walls, in the disk bed and on the unsteady cylinder benchmark 2D-2. We compare it with the full one-step delay, which diverges at $\tau \le 0.6$, and with the corrected interpolations MGULI and MGDLI, each of which is unstable on one side of $q = 1/2$.
