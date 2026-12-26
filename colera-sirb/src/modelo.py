"""Modelo SIR-B da cólera com reservatório aquático e saneamento.

Estrutura baseada em Codeço (2001), BMC Infect. Dis. 1:1, com dois controles:

    x_a : redução da exposição à água contaminada (água tratada), 0 <= x_a <= 1
    x_e : redução do despejo de vibriões na água (esgotamento),   0 <= x_e <= 1

    dS/dt = n(H - S) - a(1 - x_a) * B/(K + B) * S
    dI/dt = a(1 - x_a) * B/(K + B) * S - (r + n) I
    dR/dt = r I - n R
    dB/dt = phi + e(1 - x_e) I - delta B

phi é a entrada externa de vibriões (água contaminada vinda de fora). No modelo
básico, phi = 0. delta = mb - nb é a perda líquida de vibriões na água.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Parametros:
    H: float = 10_000.0   # população (pessoas)
    n: float = 1e-4       # natalidade = mortalidade (1/dia)
    a: float = 1.0        # taxa de exposição à água contaminada (1/dia)
    K: float = 1e6        # concentração que dá 50% de chance de infecção (células/mL)
    r: float = 0.2        # taxa de recuperação (1/dia)
    delta: float = 0.33   # perda líquida de vibriões na água (1/dia)
    e: float = 10.0       # despejo por infectado (células/mL/dia/pessoa)
    x_a: float = 0.0      # redução da exposição (água tratada)
    x_e: float = 0.0      # redução do despejo (esgotamento)
    phi: float = 0.0      # entrada externa de vibriões (células/mL/dia)

    def com(self, **mudancas) -> "Parametros":
        """Copia os parâmetros trocando apenas os informados."""
        return replace(self, **mudancas)


def numero_reproducao(p: Parametros) -> float:
    """R0 (sem controle) ou Rc (com controle), pela forma fechada."""
    a_ef, e_ef = p.a * (1 - p.x_a), p.e * (1 - p.x_e)
    return a_ef * p.H * e_ef / (p.K * p.delta * (p.r + p.n))


def numero_reproducao_ngm(p: Parametros) -> float:
    """Mesmo valor pelo raio espectral de F V^-1 (matriz de próxima geração)."""
    a_ef, e_ef = p.a * (1 - p.x_a), p.e * (1 - p.x_e)
    F = np.array([[0.0, a_ef * p.H / p.K], [0.0, 0.0]])
    V = np.array([[p.r + p.n, 0.0], [-e_ef, p.delta]])
    return float(max(abs(np.linalg.eigvals(F @ np.linalg.inv(V)))))


def suscetiveis_criticos(p: Parametros) -> float:
    """S_C de Codeço: suscetíveis necessários para haver surto (despreza n)."""
    a_ef, e_ef = p.a * (1 - p.x_a), p.e * (1 - p.x_e)
    return p.r * p.K * p.delta / (a_ef * e_ef)


def reducao_critica(R0: float) -> tuple[float, float]:
    """Redução mínima para Rc = 1: (uma única medida, cada uma de duas iguais)."""
    if R0 <= 1:
        return 0.0, 0.0
    return 1 - 1 / R0, 1 - 1 / np.sqrt(R0)


def equilibrio_endemico(p: Parametros) -> np.ndarray:
    """Equilíbrio endêmico [S, I, R, B] para phi = 0 e Rc > 1."""
    Rc = numero_reproducao(p)
    if p.phi != 0 or Rc <= 1:
        raise ValueError("O equilíbrio endêmico exige phi = 0 e Rc > 1.")
    a_ef, e_ef = p.a * (1 - p.x_a), p.e * (1 - p.x_e)
    b = p.n * (Rc - 1) / (p.n + a_ef)          # b = B/K
    S = p.H * (1 + b) / Rc
    I = b * p.K * p.delta / e_ef
    return np.array([S, I, p.r * I / p.n, b * p.K])


def derivadas(_t, y, p: Parametros):
    S, I, R, B, _ = y
    novas = p.a * (1 - p.x_a) * B / (p.K + B) * S
    return [
        p.n * (p.H - S) - novas,
        novas - (p.r + p.n) * I,
        p.r * I - p.n * R,
        p.phi + p.e * (1 - p.x_e) * I - p.delta * B,
        novas,                                  # infecções acumuladas
    ]


def simular(p: Parametros, dias: float = 365, I0: float = 1.0, B0: float = 0.0,
            pontos: int | None = None) -> dict[str, np.ndarray]:
    """Integra o modelo e devolve séries de S, I, R, B e C (infecções acumuladas)."""
    t = np.linspace(0, dias, pontos or int(dias) + 1)
    sol = solve_ivp(derivadas, (0, dias), [p.H - I0, I0, 0.0, B0, 0.0],
                    args=(p,), t_eval=t, method="LSODA", rtol=1e-8, atol=1e-8)
    if not sol.success:
        raise RuntimeError(sol.message)
    return dict(t=sol.t, S=sol.y[0], I=sol.y[1], R=sol.y[2], B=sol.y[3], C=sol.y[4])
