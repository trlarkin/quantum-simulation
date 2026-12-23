# Analytics for the adiabatic-inspired gate

Python scripts (numpy, scipy, manim) for the perfect-blockade two-level model.

- `core.py`: the repository pulse shape and a two-level propagator
- `rz.py`: Rosen-Zener (constant detuning, sech Rabi) amplitudes from Gamma functions
- `hyperbolic.py`: series solution for Omega0 sech(t/tau), Delta0 - D sech^2(t/tau), and the gate search
- `check_shapes.py`: midpoint identity on random pulses, and sqrt(CZ) solutions for seven pulse shapes
- `check_envelope.py`: leakage envelope with a detuning dip, and the effect of cutting the tails
- `check_ramp_edge.py`: leakage of the repository pulse against pulse length
- `figures.py`: manim scenes `Envelope`, `Length`, `Midpoint`
- `natural.py`: the same gate written in its natural clock, for any Rabi envelope and a detuning cap
- `figures_natural.py`: manim scenes `Collapse`, `Natural`
