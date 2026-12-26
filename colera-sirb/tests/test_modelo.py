"""Testes: reproduzem valores publicados e propriedades exatas do modelo."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from modelo import (Parametros, derivadas, equilibrio_endemico, numero_reproducao,
                    numero_reproducao_ngm, reducao_critica, simular,
                    suscetiveis_criticos)

BASE = Parametros()


@pytest.mark.parametrize("a, publicado", [(0.5, 13200), (1.0, 6600)])
def test_reproduz_limiar_publicado_por_codeco(a, publicado):
    """Tabela 2 de Codeço (2001): S_C = 13200 (a = 0,5) e 6600 (a = 1)."""
    assert suscetiveis_criticos(BASE.com(a=a)) == pytest.approx(publicado)


def test_r0_fechado_igual_a_matriz_de_proxima_geracao():
    rng = np.random.default_rng(1)
    for _ in range(200):
        p = Parametros(a=rng.uniform(.1, 2), e=rng.uniform(1, 30), r=rng.uniform(.05, .5),
                       delta=rng.uniform(.05, 1), x_a=rng.uniform(0, .9), x_e=rng.uniform(0, .9))
        assert numero_reproducao(p) == pytest.approx(numero_reproducao_ngm(p))


def test_populacao_constante_e_sem_valores_negativos():
    s = simular(BASE)
    assert np.allclose(s["S"] + s["I"] + s["R"], BASE.H, rtol=1e-6)
    assert min(s[k].min() for k in "SIRB") > -1e-6


@pytest.mark.parametrize("fator, cresce", [(0.98, False), (1.02, True)])
def test_limiar_em_r_igual_a_um(fator, cresce):
    """Perto do equilíbrio sem doença, I cresce só quando Rc > 1."""
    p = BASE.com(x_e=1 - fator / numero_reproducao(BASE))
    s = simular(p, dias=400, I0=1e-3)
    assert (s["I"][-1] > s["I"][100]) == cresce


def test_reducao_critica_leva_rc_a_um():
    uma, cada = reducao_critica(numero_reproducao(BASE))
    assert numero_reproducao(BASE.com(x_a=uma)) == pytest.approx(1)
    assert numero_reproducao(BASE.com(x_e=uma)) == pytest.approx(1)
    assert numero_reproducao(BASE.com(x_a=cada, x_e=cada)) == pytest.approx(1)


def test_equilibrio_endemico_zera_as_derivadas():
    eq = equilibrio_endemico(BASE)
    assert np.allclose(derivadas(0, [*eq, 0], BASE)[:4], 0, atol=1e-8)


def test_tamanho_final_no_regime_linear():
    """Com n = 0 e B << K, vale a equação de tamanho final z = 1 - exp(-R0 z)."""
    # a e K multiplicados por 1000: R0 não muda e B/K fica desprezível.
    p = BASE.com(n=0, a=1000.0, K=1e9)
    R0 = numero_reproducao(p)
    z = brentq(lambda x: x - 1 + np.exp(-R0 * x), 1e-3, 1)
    assert simular(p, dias=1500, I0=1e-2)["C"][-1] / p.H == pytest.approx(z, rel=2e-3)


def test_importacao_razao_das_incidencias():
    """Com Rc < 1 e importação fraca: incidência(água)/incidência(esgoto) = 1 - x."""
    x = 0.5
    ag = simular(BASE.com(x_a=x, phi=1e-3), I0=0, dias=300)
    es = simular(BASE.com(x_e=x, phi=1e-3), I0=0, dias=300)
    assert numero_reproducao(BASE.com(x_a=x)) < 1
    assert ag["I"][-1] / es["I"][-1] == pytest.approx(1 - x, rel=1e-2)
