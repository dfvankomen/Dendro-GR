"""Slow-start lapse (SSL) and Hamiltonian damping (CAHD) terms of the GPU RHS.

The same terms as bssn.py's sslGaugeCondition and enableCAHD, written in the
staged symbols of the GPU equations. Run in this directory:
python3 bssn_ssl_cahd_gpu.py
CITE: Etienne 2024, arXiv:2404.01137 (both terms; the 1 + 10 dx^2 that softens
CAHD on coarse blocks is bssn.py's own).
"""

from pathlib import Path

from sympy import Rational, ccode, cse, exp, numbered_symbols, symbols

import dendro

OUT = Path(__file__).resolve().parent / "../BSSN_GR/cuda/scripts"

a = dendro.scalar("alpha", "[pp]")
chi = dendro.scalar("chi", "[pp]")
K = dendro.scalar("K", "[pp]")
At = dendro.sym_3x3("At", "[pp]")
igt = dendro.sym_3x3("DENDRO_igt", "")
R = dendro.sym_3x3("DENDRO_RIJ", "")
h, sig, t, C_CAHD, dx_i, dt = symbols("h_ssl sig_ssl t BSSN_CAHD_C dx_i dt")


def ssl():
    W = chi ** Rational(1, 2)
    return -W * (h * exp(-(t**2) / (2 * sig**2))) * (a - W)


def cahd():
    dendro.inv_metric = igt
    ham = (
        sum(chi * igt[j, k] * R[j, k] for j, k in dendro.e_ij)
        - dendro.sqr(At)
        + Rational(2, 3) * K**2
    )
    return C_CAHD * chi * (dx_i**2 / (1 + 10 * dx_i**2) / dt) * ham


def code(expr):
    """C code with squares as products; pow is slow on the GPU."""
    powers = [
        (lambda b, e: e == 2, lambda b, e: f"(({b})*({b}))"),
        (lambda b, e: e == Rational(1, 2), lambda b, e: f"sqrt({b})"),
        (lambda b, e: e == -1, lambda b, e: f"(1.0/({b}))"),
        (lambda b, e: True, "pow"),
    ]
    return ccode(expr, user_functions={"Pow": powers})


def write(name, target, term):
    temps, (result,) = cse([term], symbols=numbered_symbols("DENDRO_"))
    lines = [
        "// Generated: cd CodeGen && python3 bssn_ssl_cahd_gpu.py",
    ]
    lines += [f"const double {s} = {code(e)};" for s, e in temps]
    lines.append(f"{target}[pp] += {code(result)};")
    (OUT / name).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    write("bssneqs_ssl.cpp", "a_rhs", ssl())
    write("bssneqs_cahd.cpp", "chi_rhs", cahd())
