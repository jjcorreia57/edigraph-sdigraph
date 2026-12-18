# E-Digraph / S-Digraph — versão 1.0.2

Autor: Jornandes Jesús Correia (UESB). Licença MIT (arquivo `LICENSE`).

Implementação das regras geométricas dos E-Digraph e S-Digraph. A versão 1.0.1 acrescenta a comparação explícita das duas ordens de derivação e programas de verificação simbólica para um gás ideal monoatômico. A versão 1.0.2 corrige a seleção das variáveis intermediárias negativas do Bloco II do S-Digraph e acrescenta um teste de cobertura dos dois blocos.

## Ambiente e dependências

O módulo principal utiliza apenas a biblioteca padrão do Python. Os dois programas de validação simbólica requerem SymPy. Ambiente utilizado pelo autor em 10/12/2026: Ubuntu, Python 3.12.3 e SymPy 1.12. Em ambiente virtual, a dependência pode ser instalada com `python -m pip install -r requirements.txt`. No Ubuntu 24.04, pode-se utilizar o pacote `python3-sympy`.

## Uso

```bash
python3 edigraph_sdigraph.py energia U V
python3 edigraph_sdigraph.py energia U 'V,S'
python3 edigraph_sdigraph.py --comparar entropia S U V
python3 edigraph_sdigraph.py --comparar energia U S V
python3 edigraph_sdigraph.py --comparar energia F T V
python3 edigraph_sdigraph.py --verificar
```

A função `calcular_derivada(representacao, funcao, variavel)` recebe três strings. A representação é `energia` ou `entropia`; a variável pode ser uma variável natural ou uma rota de duas derivações (por exemplo `V,S` ou `V -> S`). A forma explícita `-P,S` também é aceita. A função `comparar_variaveis_duas_ordens(representacao, funcao, variavel_a, variavel_b)` compara as duas ordens para variáveis naturais distintas.

Na primeira ordem, a saída identifica a grandeza conjugada, seu sinal e as variáveis mantidas constantes. Nas derivações sucessivas, a saída geométrica indica uma extremidade do eixo remanescente; não corresponde ao valor analítico nem à dimensão física da derivada cruzada. O sinal da intermediária determina se a indicação inicial da Regra da Mão Direita deve ser invertida. O comparador explicita os sinais, as inversões, os vetores finais e a relação entre as orientações.

Para os vetores finais R_ij e R_ji e os sinais s_i e s_j das respectivas intermediárias, a relação geométrica é R_ji = -s_i s_j R_ij. Sinais iguais selecionam extremidades opostas; sinais opostos selecionam a mesma extremidade. A igualdade das derivadas cruzadas decorre do Teorema de Schwarz, sob as condições de regularidade pertinentes, e não da coincidência das extremidades.

## Verificação e reprodução

```bash
sha256sum -c SHA256SUMS.txt
python3 edigraph_sdigraph.py --verificar
python3 validar_gas_ideal.py
python3 validar_gas_ideal_todos_vertices.py
python3 validar_blocos_sdigraph.py
```

- `--verificar`: 21 pares de variáveis naturais por representação; em cada uma, 10 pares indicam a mesma extremidade e 11 indicam extremidades opostas. Verifica a previsão geométrica, não constitui validação física independente.
- `validar_gas_ideal.py`: confronta as leituras de primeira ordem e as derivadas cruzadas reconstruídas para U e S com diferenciação simbólica das relações fundamentais.
- `validar_gas_ideal_todos_vertices.py`: constrói os potenciais e funções características do gás ideal monoatômico por transformações de Legendre e usa Jacobianos simbólicos para diferenciar em relação às variáveis naturais. São 42 derivadas primeiras e 42 pares de derivadas cruzadas (21 de cada tipo por representação). Os vértices nulos são tratados separadamente pelas identidades de Euler.

- `validar_blocos_sdigraph.py`: verifica as 36 operações geométricas dos Blocos I e II, a cobertura das 24 formas operacionais efetivas e das 42 sequências ordenadas do S-Digraph. Constitui um teste de consistência interna, não uma validação termodinâmica independente.

A validação simbólica é restrita ao modelo estudado e aos domínios em que o determinante do Jacobiano da carta natural não se anula. Os programas verificam leituras de primeira ordem e relações analíticas reconstruídas a partir delas, não um significado termodinâmico para as extremidades geométricas. Não demonstram eficácia didática.

## Rastreabilidade

A versão 1.0.1 permanece preservada. A versão 1.0.2
modifica exclusivamente o conjunto de operações
negativas do Bloco II e o identificador de versão
do módulo principal. Acrescenta-se o programa
validar_blocos_sdigraph.py.

Os algoritmos de derivação e os dois programas de
validação simbólica permanecem inalterados.

O arquivo RESULTADOS_VALIDACAO.txt registra os testes
realizados no ambiente Ubuntu. O manifesto SHA256SUMS.txt
registra a integridade dos arquivos desta distribuição.

## Histórico e citação

- Versão 1.0.0: implementação inicial.
- Versão 1.0.1: comparação de ordens e validação simbólica.
- Versão 1.0.2: correção do Bloco II e verificação de
  cobertura das operações geométricas.

O DOI específico da versão 1.0.2 deverá ser obtido
do registro correspondente no Zenodo.
