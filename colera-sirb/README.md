# Cólera com reservatório aquático (SIR-B): efeitos do saneamento sobre o R₀

Projeto da disciplina de Epidemiologia Computacional (BSI/UFRPE, 2026.2).
Autor: Diego Clebson Nogueira de Lima.

**Artigo:** [`artigo/artigo.pdf`](artigo/artigo.pdf) · **Prompts de IA:** [`prompts/PROMPTS_IA.md`](prompts/PROMPTS_IA.md)

## O que o projeto faz

Compara duas formas de saneamento em um modelo de cólera transmitida pela água:

- `x_a`: reduzir a exposição das pessoas à água contaminada (água tratada);
- `x_e`: reduzir o despejo de vibriões na água (esgotamento).

```
dS/dt = n(H - S) - a(1 - x_a) B/(K + B) S
dI/dt = a(1 - x_a) B/(K + B) S - (r + n) I
dR/dt = r I - n R
dB/dt = phi + e(1 - x_e) I - delta B

Rc = a e H / (K delta (r + n)) * (1 - x_a)(1 - x_e)
```

## Principais resultados

| Cenário | Rc | Infecções em 1 ano (10 mil pessoas) |
|---|---|---|
| Sem intervenção | 1,51 | 5.869 |
| Só água, −20% | 1,21 | 3.056 |
| Só esgoto, −20% | 1,21 | 3.064 |
| Água e esgoto, −20% cada | 0,97 | 23 |

- Para impedir o surto: 34,0% de redução em uma medida ou 18,7% em cada uma de duas.
- Com contaminação vinda de fora e o mesmo Rc = 0,76, agir só no esgoto resulta em 1,9 vez o número de infecções de agir só na água.

Os parâmetros são de uma comunidade hipotética (Codeço, 2001). Os números ilustram o mecanismo e não são previsões.

## Como executar

Requer Python 3.10 ou superior.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest                 # 10 testes
python src/analises.py           # refaz tabelas, figuras e números (menos de 1 min)
```

Para recompilar o artigo: `cd artigo && latexmk -pdf artigo.tex`, ou envie a pasta `artigo/` ao Overleaf.

Para testar outra comunidade:

```python
# execute dentro de src/
from modelo import Parametros, numero_reproducao, simular
p = Parametros(H=50_000, a=0.4, x_a=0.3)
print(numero_reproducao(p), simular(p, dias=365)["C"][-1])
```

## Estrutura

```
src/modelo.py          equações, R0, equilíbrio e simulação
src/analises.py        cenários, figuras, sensibilidade e números do artigo
tests/test_modelo.py   verificação contra valores publicados e propriedades exatas
resultados/            tabelas em CSV
artigo/                artigo em LaTeX e PDF, com figuras
prompts/               prompts usados com a IA
```

## Referência principal

Codeço, C. T. Endemic and epidemic dynamics of cholera: the role of the aquatic reservoir. *BMC Infect. Dis.* 1, 1 (2001). https://doi.org/10.1186/1471-2334-1-1
