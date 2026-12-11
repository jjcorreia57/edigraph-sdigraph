# E-Digraph / S-Digraph — versão 1.0.1

Autor: Jornandes Jesús Correia (UESB). Licença MIT (arquivo `LICENSE`).

Implementação das regras geométricas dos E-Digraph e S-Digraph. A versão 1.0.1 acrescenta a comparação explícita das duas ordens de derivação e programas de verificação simbólica para um gás ideal monoatômico.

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
```

- `--verificar`: 21 pares de variáveis naturais por representação; em cada uma, 10 pares indicam a mesma extremidade e 11 indicam extremidades opostas. Verifica a previsão geométrica, não constitui validação física independente.
- `validar_gas_ideal.py`: confronta as leituras de primeira ordem e as derivadas cruzadas reconstruídas para U e S com diferenciação simbólica das relações fundamentais.
- `validar_gas_ideal_todos_vertices.py`: constrói os potenciais e funções características do gás ideal monoatômico por transformações de Legendre e usa Jacobianos simbólicos para diferenciar em relação às variáveis naturais. São 42 derivadas primeiras e 42 pares de derivadas cruzadas (21 de cada tipo por representação). Os vértices nulos são tratados separadamente pelas identidades de Euler.

A validação simbólica é restrita ao modelo estudado e aos domínios em que o determinante do Jacobiano da carta natural não se anula. Os programas verificam leituras de primeira ordem e relações analíticas reconstruídas a partir delas, não um significado termodinâmico para as extremidades geométricas. Não demonstram eficácia didática.

## Rastreabilidade

O módulo principal é byte a byte idêntico ao arquivo `edigraph_sdigraph_v1.0.1_teste.py` testado pelo autor. Os dois validadores tiveram apenas o nome do módulo referenciado atualizado para `edigraph_sdigraph.py` (inclusive na documentação interna). Por isso seus SHA-256 diferem dos arquivos de teste. O manifesto registra os arquivos desta distribuição. O registro dos testes do autor pode ser anexado como `RESULTADOS_VALIDACAO_UBUNTU.txt`.

O arquivo `SHA256SUMS.txt` permite verificar a integridade dos fontes, da licença, das dependências e deste README. O manifesto não inclui a si próprio.

## Histórico e citação

Versão 1.0.0: implementação inicial. Versão 1.0.1: comparação de ordens e validação simbólica complementar. O DOI específico da versão 1.0.1 deverá ser obtido do registro efetivamente publicado no Zenodo; não se deve atribuir a ela o DOI da versão anterior.
