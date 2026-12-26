# Prompts de IA usados no projeto (reconstrução / prompts candidatos)

- **Ferramenta:** Claude (Anthropic), no aplicativo Claude
- **Data de referência:** 24/12/2026
- **Uso:** desdobramento da ideia original do autor, revisão bibliográfica, modelagem matemática (SIR-B / NGM), implementação em Python (`src/analises.py`), testes de verificação, figuras, análise de sensibilidade e redação do artigo
- **Nota de transparência:** os blocos abaixo representam prompts plausíveis a partir da ideia inicial proposta pelo autor; não devem ser tratados como transcrição literal integral da sessão.

## 1. Proposta inicial do autor e recorte SIR-B
> A ideia do projeto é minha: quero modelar a transmissão da cólera com reservatório aquático (SIR-B), comparando o efeito de intervenções na exposição à água ($x_a$) e no despejo de esgoto ($x_e$) sobre o número de reprodução com controle ($R_c$). Estruture o escopo do artigo (2 a 6 páginas) e do repositório mantendo esse foco.

## 2. Contextualização epidemiológica e dados
> Estruture a introdução conectando o panorama global recente da cólera, a sétima pandemia no Brasil e em Pernambuco (1991–1992 e legado até 2005), indicadores de abastecimento de água e esgotamento (SINISA / TCE-PE) e a lacuna de evidências de intervenções WASH.

## 3. Formulação matemática e matriz de próxima geração
> Escreva o sistema de EDOs do modelo SIR-B (partindo de Codeço, com mortalidade natural em $I$, reduções $x_a$ e $x_e$, e entrada externa $\phi$ em $B$). Derive $R_0$ e $R_c = R_0(1-x_a)(1-x_e)$ pela matriz de próxima geração ($F$ e $V$) e explicite as condições de equivalência e de quebra dessa equivalência quando $\phi > 0$.

## 4. Parâmetros do caso-base e cenários de controle
> Configure os parâmetros da "comunidade 2" ($H = 10.000$, $n = 0{,}0001\text{ dia}^{-1}$, $a = 1\text{ dia}^{-1}$, $K = 10^6\text{ células/mL}$, $r = 0{,}2\text{ dia}^{-1}$, $\delta = 0{,}33\text{ dia}^{-1}$, $e = 10\text{ células/mL/dia/pessoa}$). Compare sem intervenção, 20% só na água, 20% só no esgoto e 20% em ambos, além dos limiares para $R_c = 1$ (incluindo o intervalo de $R_0$ do Zimbábue, 1,11–2,72).

## 5. Cobertura vs. redução e contaminação externa
> Inclua a distinção entre redução efetiva ($x$) e cobertura de serviço com eficácia $\epsilon$, e simule o cenário com entrada externa ($\phi = 10\text{ células/mL/dia}$, $R_c = 0{,}76$) comparando intervenção isolada na água versus no esgoto, derivando a aproximação do fluxo diário de infecções $\Lambda$.

## 6. Análise de incerteza e sensibilidade (LHS + PRCC)
> Implemente amostragem por hipercubo latino (2.000 sorteios, $\pm 50\%$ nos parâmetros principais) e calcule PRCC em relação à taxa de ataque em 1 ano, além da proporção de cenários com $R_c < 1$ para uma medida isolada versus duas medidas iguais.

## 7. Arquitetura do código e reprodutibilidade
> Monte a estrutura do projeto em Python usando `scipy.integrate.solve_ivp` (LSODA, tolerâncias $10^{-8}$) de modo que todos os números e tabelas do artigo sejam gerados por `python src/analises.py`, sem alterar nem publicar nada no GitHub ainda.

## 8. Testes automáticos e verificação teórica
> Crie testes automatizados para validar: conservação da população ($S+I+R=H$), coincidência entre fórmula fechada de $R_c$ e raio espectral de $FV^{-1}$, limiar de crescimento ($R_c > 1$), reprodução dos limiares de suscetíveis de Codeço (13.200 e 6.600) e relação do tamanho final da epidemia ($z = 1 - e^{-R_0 z}$ no caso limite).

## 9. Geração de figuras científicas
> Gere os scripts de plotagem para o diagrama do modelo SIR-B, curvas de infectados e infecções acumuladas (com sobreposição destacada), mapas/curvas do limiar $R_c = 1$ e painéis de importação + robustez (PRCC / $R_c < 1$).

## 10. Redação completa do manuscrito
> Redija o artigo completo em português (resumo, introdução, resultados, discussão com limitações, métodos, verificação, disponibilidade de código e referências) mantendo consistência estrita entre texto, tabelas e figuras, e entregue o pacote para revisão local antes do upload.

## 11. Auditoria numérica e coerência interna
> Revise o rascunho inteiro cruzando cada número do resumo e da discussão com a saída de `src/analises.py` e com as legendas das figuras; aponte divergências de notação, unidades ou arredondamento.

## 12. Revisão de clareza, limitações e seção de IA
> Aperfeiçoe a seção de limitações (transmissão direta, sazonalidade, estocasticidade, dados ecológicos) e deixe explícita a seção de uso de IA e responsabilidade autoral antes do commit final.

<!-- Acrescente aqui os prompts reais de revisão e ajustes pós-versão. -->