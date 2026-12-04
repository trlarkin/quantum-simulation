"""Level diagrams for the π-light ⁸⁸Sr gate (manim Community).

    manim -qh -s level_diagrams.py SingleAtomPi     # img/levels_single_atom.png
    manim -qh -s level_diagrams.py PairBlockade     # img/levels_pair_blockade.png
    manim -qh -s level_diagrams.py AllInputs        # img/levels_inputs.png

`-s` saves the last frame; copy the PNGs from media/images/level_diagrams/ to img/.
Numbers are for the defaults of `sr88_gate` (box pulse Ω = 2π × 2 MHz, Δ = Ω/√3,
τ = π√3/Ω, B = 0, d_min = 50 nm, a = 354 nm, C₃ = 2π × 4.30 kHz·µm³).
Needs manim Community (tested with 0.22) and no LaTeX: all text is Pango `Text`.
"""
from math import sqrt
from manim import (Scene, Text, Line, Arrow, DoubleArrow, DashedLine, VGroup, Dot,
                   config, UP, DOWN, LEFT, RIGHT, ORIGIN, WHITE, BLACK, GRAY, BLUE_D, RED_D,
                   PURPLE_D, GREEN_D, ORANGE)

config.background_color = WHITE
FONT = "DejaVu Sans"
INK = BLACK


def T(s, size=24, color=INK, **kw):
    return Text(s, font=FONT, font_size=size, color=color, **kw)


def cg(m, q=0):
    """⟨2 m; 1 q | 3 m+q⟩ for the J = 2 → J' = 3 line (closed form)."""
    mp = m + q
    if q == 0:
        return sqrt((3 - m) * (3 + m) / 15)
    if q == 1:
        return sqrt((3 + mp) * (3 + mp - 1) / 30)
    return sqrt((3 - mp) * (3 - mp - 1) / 30)


def level(x, y, w=0.9, color=INK, stroke=4):
    return Line([x - w / 2, y, 0], [x + w / 2, y, 0], color=color, stroke_width=stroke)


C3 = 4.30e-3          # MHz·µm³ (C₃/2π)
B = 0.0               # gauss
OMEGA = 2.0           # MHz, Ω/2π
DET = OMEGA / sqrt(3) # MHz, Δ/2π
MUB = 1.39962449      # MHz/G
DELTA0 = (2 - (-2)) * MUB * B / 6                      # = (2/3) μ_B B  (MHz)
J50 = -2 / 3 * C3 / 0.050**3                           # MHz
JA = -2 / 3 * C3 / 0.354**3


class SingleAtomPi(Scene):
    """³P₂ and ³D₃ Zeeman sublevels, π arrows m → m with ⟨2 m;1 0|3 m⟩."""

    def construct(self):
        dx, yg, ye = 1.55, -2.0, 1.6
        title = T("π light on ³P₂ → ³D₃ (2.923 µm): Δm = 0", 30).to_edge(UP, buff=0.3)
        self.add(title)
        P2 = {-2: "g₀", -1: "a", 0: "b", 1: "c", 2: "g₁"}
        D3 = {-3: "r", -2: "e₀", -1: "f", 0: "u", 1: "v", 2: "e₁", 3: "t"}
        for m, lab in D3.items():
            col = BLUE_D if m in (-2, 2) else INK
            self.add(level(m * dx, ye, color=col))
            self.add(T(lab, 24, col).next_to([m * dx, ye, 0], UP, buff=0.12))
            self.add(T(f"{m:+d}" if m else "0", 18, GRAY).next_to([m * dx, ye, 0], DOWN, buff=0.1))
        for m, lab in P2.items():
            col = BLUE_D if m in (-2, 2) else INK
            self.add(level(m * dx, yg, color=col))
            self.add(T(lab, 24, col).next_to([m * dx, yg, 0], DOWN, buff=0.12))
        for m in P2:
            c = cg(m)
            qubit = m in (-2, 2)
            col = RED_D if qubit else GRAY
            ar = Arrow([m * dx, yg + 0.05, 0], [m * dx, ye - 0.3, 0], buff=0, color=col,
                       stroke_width=6 if qubit else 3, max_tip_length_to_length_ratio=0.08)
            self.add(ar)
            lab = {2: "1/√3", 1: "√(8/15)", 0: "√(9/15)"}[abs(m)]
            self.add(T(f"{lab}\n= {c:.3f}", 18, col).next_to(ar, RIGHT, buff=0.08).shift(0.4 * DOWN))
        self.add(T("³D₃", 28).move_to([-6.2, ye, 0]), T("³P₂", 28).move_to([-6.2, yg, 0]))
        self.add(T("m", 20, GRAY).move_to([-6.2, ye - 0.35, 0]))
        note = T("arrows: ⟨2 m; 1 0 | 3 m⟩.  Qubit lines g₀ → e₀ and g₁ → e₁ are equally strong.\n"
                 f"B = 0: both lines degenerate. Box pulse Ω = 2π × {OMEGA:g} MHz, Δ = Ω/√3 = 2π × {DET:.3f} MHz,\n"
                 "τ = π√3/Ω: each free atom does one full detuned cycle and returns with a phase i.", 19).to_edge(DOWN, buff=0.25)
        self.add(note)


class PairBlockade(Scene):
    """Input |10⟩ = |g₁g₀⟩: the two driven pair states and their exchange."""

    def construct(self):
        self.add(T("Input |10⟩ = |g₁g₀⟩ at R = d_min = 50 nm", 30).to_edge(UP, buff=0.3))
        # ── left: the two atoms' ladders and the flip-flop ──
        x1, x2, yg, ye = -5.2, -2.6, -1.6, 1.4
        for x, gl, el, name in ((x1, "g₁", "e₁", "atom 1"), (x2, "g₀", "e₀", "atom 2")):
            self.add(level(x, yg, 1.1, BLUE_D), level(x, ye, 1.1, BLUE_D))
            self.add(T(gl, 24, BLUE_D).next_to([x + 0.55, yg, 0], RIGHT, buff=0.1),
                     T(el, 24, BLUE_D).next_to([x + 0.55, ye, 0], RIGHT, buff=0.1),
                     T(name, 22).move_to([x, yg - 0.7, 0]))
        a1 = Arrow([x1 - 0.15, ye - 0.05, 0], [x1 - 0.15, yg + 0.05, 0], buff=0, color=PURPLE_D, stroke_width=5)
        a2 = Arrow([x2 - 0.15, yg + 0.05, 0], [x2 - 0.15, ye - 0.05, 0], buff=0, color=PURPLE_D, stroke_width=5)
        self.add(a1, a2,
                 T("d̂ᶻ: 1/√3", 18, PURPLE_D).next_to(a1, LEFT, buff=0.05),
                 T("d̂ᶻ: 1/√3", 18, PURPLE_D).next_to(a2, LEFT, buff=0.05))
        self.add(T("flip-flop |e₁g₀⟩ ↔ |g₁e₀⟩\nJ = −2 · (1/√3)(1/√3) · C₃/R³\n   = −(2/3) C₃/R³"
                   f" = {J50:.1f} MHz", 19, PURPLE_D).move_to([-3.9, 2.85, 0]))
        # ── right: pair-state energies ──
        xs, yb = 1.8, -2.2
        s = 0.055                                  # units per MHz
        self.add(level(xs, yb, 1.6, BLUE_D), T("|g₁g₀⟩", 22, BLUE_D).next_to([xs, yb, 0], DOWN, buff=0.15))
        y_e1g0 = 1.0
        y_g1e0 = y_e1g0 + s * DELTA0
        xa, xb = xs - 1.2, xs + 1.2
        self.add(level(xa, y_e1g0, 1.2), T("|e₁g₀⟩", 22).next_to([xa - 0.6, y_e1g0, 0], LEFT, buff=0.1))
        self.add(level(xb, y_g1e0, 1.2), T("|g₁e₀⟩", 22).next_to([xb + 0.6, y_g1e0, 0], RIGHT, buff=0.1))
        y_las = y_e1g0 + s * DET * 4               # Δ drawn ×4 so it is visible
        self.add(DashedLine([xs - 2.0, y_las, 0], [4.5, y_las, 0], color=GRAY, stroke_width=2),
                 T(f"laser\nΔ = {DET:.2f} MHz\n(drawn ×4)", 14, GRAY).next_to([4.5, y_las, 0], RIGHT, buff=0.08))
        r1 = Arrow([xa, yb, 0], [xa, y_e1g0, 0], buff=0, color=RED_D, stroke_width=6)
        r2 = Arrow([xb, yb, 0], [xb, y_g1e0, 0], buff=0, color=ORANGE, stroke_width=4)
        self.add(r1, r2,
                 T("Ω (atom 1;\nCG 1/√3\nincluded)", 17, RED_D).next_to(r1, LEFT, buff=0.08).shift(0.6 * DOWN),
                 T("Ω (atom 2)", 17, ORANGE).next_to(r2, LEFT, buff=0.08).shift(0.9 * DOWN))
        self.add(DoubleArrow([xa + 0.6, y_e1g0, 0], [xb - 0.6, y_g1e0, 0], buff=0.05,
                             color=PURPLE_D, stroke_width=4, tip_length=0.2),
                 T(f"J = {J50:.1f} MHz", 18, PURPLE_D).move_to([xs, (y_e1g0 + y_g1e0) / 2 - 0.45, 0]))
        # dressed (exchange + Zeeman) states
        d = DELTA0
        Ep, Em = d / 2 + sqrt(d * d / 4 + J50 ** 2), d / 2 - sqrt(d * d / 4 + J50 ** 2)
        xd = 5.9
        for E, lab in ((Ep, "antisym. (dark)"), (Em, "sym. (bright)")):
            y = y_e1g0 + s * E
            self.add(level(xd, y, 1.1, GREEN_D),
                     T(f"{E:+.1f} MHz\n{lab}", 16, GREEN_D).next_to([xd, y, 0], DOWN, buff=0.08))
        self.add(T("dressed by J", 20, GREEN_D).move_to([xd, 2.8, 0]))
        self.add(T(f"The laser reaches the symmetric state with √2 Ω, but it sits {abs(Em):.1f} MHz away (≫ Ω = {OMEGA:g} MHz):\n"
                   "|10⟩ stays in |g₁g₀⟩ and keeps phase ≈ +1, while free atoms return with i each.",
                   17).to_edge(DOWN, buff=0.25))


class AllInputs(Scene):
    """What the π pulse does on each computational input."""

    def construct(self):
        self.add(T("Box pulse Δ = Ω/√3, τ = π√3/Ω on the four inputs", 30).to_edge(UP, buff=0.3))
        rows = [
            ("|00⟩ = |g₀g₀⟩", "a", f"both driven, J = {1e3 * JA:.0f} kHz ≪ Ω", "one cycle each", "i · i = −1"),
            ("|01⟩ = |g₀g₁⟩", "≈ 2a − d_min", "both driven, J ≈ 0", "one cycle each", "i · i = −1"),
            ("|10⟩ = |g₁g₀⟩", "d_min", f"|e₁g₀⟩ ↔ |g₁e₀⟩, J = {J50:.0f} MHz", "blockaded", "≈ +1"),
            ("|11⟩ = |g₁g₁⟩", "a", f"both driven, J = {1e3 * JA:.0f} kHz ≪ Ω", "one cycle each", "i · i = −1"),
        ]
        hdr = ["input", "R", "laser + exchange", "result", "phase"]
        xs = [-5.4, -3.2, -0.2, 3.5, 5.9]
        for x, h in zip(xs, hdr):
            self.add(T(h, 22, GRAY).move_to([x, 2.4, 0]))
        for i, row in enumerate(rows):
            y = 1.4 - 1.15 * i
            for j, (x, c) in enumerate(zip(xs, row)):
                col = RED_D if (i == 2 and j in (2, 3)) else INK
                self.add(T(c, 19, col).move_to([x, y, 0]))
        self.add(T("φ_c = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁ = π − φ_b: a CZ when the residual blockade phase φ_b is small.\n"
                   "One atom: √(Ω² + Δ²) τ = (2Ω/√3)(π√3/Ω) = 2π, and the ground amplitude returns as −e^(iΔτ/2) = −i.", 19).to_edge(DOWN, buff=0.4))
